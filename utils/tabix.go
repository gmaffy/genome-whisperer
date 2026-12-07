package utils

import (
	"bytes"
	"encoding/binary"
	"fmt"
	"os"

	"github.com/biogo/hts/bgzf"
)

// TBI writer following the SAMtools tabix specification. Builds the .tbi
// directly from exact BGZF virtual offsets in the same pass as writing,
// without spawning an external tabix/bcftools subprocess.

const (
	tbiTileShift = 14 // 16 kb linear-index tiles
	// TBIMaxPos is the largest 1-based end coordinate addressable by .tbi (2^29 bp).
	TBIMaxPos = 1 << 29
	// tbiMetaBin is the htslib/SAMtools pseudo-bin (37450) that stores per-contig
	// byte span and record count so `bcftools index -s` and `bcftools index -n`
	// report exact counts in O(1) without scanning the VCF.
	tbiMetaBin = uint32(37450)
)

// TabixIndexEntry records one VCF record's genomic span and BGZF virtual offsets.
type TabixIndexEntry struct {
	Chrom      string
	Beg, End   int
	BegV, EndV VPos
}

// reg2bin is the UCSC binning scheme used by BAI/TBI (end is exclusive).
func reg2bin(beg, end int) uint32 {
	end--
	switch {
	case beg>>14 == end>>14:
		return uint32(((1<<15)-1)/7 + (beg >> 14))
	case beg>>17 == end>>17:
		return uint32(((1<<12)-1)/7 + (beg >> 17))
	case beg>>20 == end>>20:
		return uint32(((1<<9)-1)/7 + (beg >> 20))
	case beg>>23 == end>>23:
		return uint32(((1<<6)-1)/7 + (beg >> 23))
	case beg>>26 == end>>26:
		return uint32(((1<<3)-1)/7 + (beg >> 26))
	}
	return 0
}

type tbiChunk struct{ beg, end uint64 }

type tbiRef struct {
	name     string
	binOrder []uint32
	bins     map[uint32][]tbiChunk
	linear   []uint64
	firstBeg uint64
	lastEnd  uint64
	nRecords uint64
}

func voff(file int64, block uint16) uint64 { return uint64(file)<<16 | uint64(block) }

// WriteTabix builds a .tbi index from exact virtual offsets recorded while
// writing via bw (which must already be closed). Unsorted input or positions
// beyond 2^29 bp return an error.
func WriteTabix(path string, bw *BGZFWriter, entries []TabixIndexEntry) error {
	var refs []*tbiRef
	seen := map[string]bool{}
	var cur *tbiRef
	lastBeg := -1
	for _, e := range entries {
		if cur == nil || cur.name != e.Chrom {
			if seen[e.Chrom] {
				return fmt.Errorf("input is not sorted: %s appears in more than one block", e.Chrom)
			}
			seen[e.Chrom] = true
			cur = &tbiRef{name: e.Chrom, bins: map[uint32][]tbiChunk{}}
			refs = append(refs, cur)
			lastBeg = -1
		}
		if e.Beg < lastBeg {
			return fmt.Errorf("input is not sorted at %s:%d", e.Chrom, e.Beg+1)
		}
		if e.End > TBIMaxPos {
			return fmt.Errorf("%s:%d is beyond the 2^29 bp TBI limit (index with `tabix -C` for CSI)", e.Chrom, e.Beg+1)
		}
		lastBeg = e.Beg
		end := e.End
		if end <= e.Beg {
			end = e.Beg + 1
		}
		bf, bo := bw.VirtualOffset(e.BegV)
		ef, eo := bw.VirtualOffset(e.EndV)
		c := tbiChunk{voff(bf, bo), voff(ef, eo)}
		if cur.nRecords == 0 {
			cur.firstBeg = c.beg
		}
		if c.end > cur.lastEnd {
			cur.lastEnd = c.end
		}
		cur.nRecords++

		bin := reg2bin(e.Beg, end)
		chunks, ok := cur.bins[bin]
		if !ok {
			cur.binOrder = append(cur.binOrder, bin)
		}
		if n := len(chunks); n > 0 && chunks[n-1].end >= c.beg {
			if c.end > chunks[n-1].end {
				chunks[n-1].end = c.end
			}
		} else {
			chunks = append(chunks, c)
		}
		cur.bins[bin] = chunks

		for t := e.Beg >> tbiTileShift; t <= (end-1)>>tbiTileShift; t++ {
			for len(cur.linear) <= t {
				cur.linear = append(cur.linear, 0)
			}
			if cur.linear[t] == 0 {
				cur.linear[t] = c.beg
			}
		}
	}
	// Tiles without records point at the previous tile's offset (htslib does
	// the same), so a query starting in an empty tile still scans forward.
	// Also append the htslib metadata pseudo-bin (37450) carrying per-contig
	// record counts so `bcftools index -s` / `-n` work in O(1).
	for _, r := range refs {
		for t := 1; t < len(r.linear); t++ {
			if r.linear[t] == 0 {
				r.linear[t] = r.linear[t-1]
			}
		}
		if r.nRecords > 0 {
			r.binOrder = append(r.binOrder, tbiMetaBin)
			r.bins[tbiMetaBin] = []tbiChunk{
				{beg: r.firstBeg, end: r.lastEnd},
				{beg: r.nRecords, end: 0},
			}
		}
	}

	var b bytes.Buffer
	le := binary.LittleEndian
	w32 := func(v int32) { _ = binary.Write(&b, le, v) }
	b.WriteString("TBI\x01")
	w32(int32(len(refs)))
	w32(2)   // format: VCF
	w32(1)   // col_seq
	w32(2)   // col_beg
	w32(0)   // col_end
	w32('#') // meta char
	w32(0)   // skip
	var names bytes.Buffer
	for _, r := range refs {
		names.WriteString(r.name)
		names.WriteByte(0)
	}
	w32(int32(names.Len()))
	b.Write(names.Bytes())
	for _, r := range refs {
		w32(int32(len(r.binOrder)))
		for _, bin := range r.binOrder {
			_ = binary.Write(&b, le, bin)
			cs := r.bins[bin]
			w32(int32(len(cs)))
			for _, c := range cs {
				_ = binary.Write(&b, le, c.beg)
				_ = binary.Write(&b, le, c.end)
			}
		}
		w32(int32(len(r.linear)))
		for _, o := range r.linear {
			_ = binary.Write(&b, le, o)
		}
	}

	f, err := os.Create(path)
	if err != nil {
		return err
	}
	zw := bgzf.NewWriter(f, 1)
	if _, err := zw.Write(b.Bytes()); err != nil {
		_ = zw.Close()
		_ = f.Close()
		return err
	}
	if err := zw.Close(); err != nil {
		_ = f.Close()
		return err
	}
	return f.Close()
}
