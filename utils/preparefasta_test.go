package utils

import (
	"bytes"
	"encoding/binary"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
)

var testSeqs = []FaiSeq{{"chr1", 1003}, {"chr2", 2000}, {"chrN", 517}}

func writeFile(t *testing.T, path, content string) {
	t.Helper()
	if err := os.WriteFile(path, []byte(content), 0o644); err != nil {
		t.Fatal(err)
	}
}

// writeBwaIndex writes .ann/.amb/.pac files shaped exactly as bwa writes them
// for testSeqs (checked against bwa 0.7 output).
func writeBwaIndex(t *testing.T, prefix string, seqs []FaiSeq) {
	t.Helper()
	total := totalLen(seqs)
	var ann strings.Builder
	ann.WriteString(itoa(total) + " " + itoa(int64(len(seqs))) + " 11\n")
	var off int64
	for _, s := range seqs {
		ann.WriteString("0 " + s.Name + " (null)\n" + itoa(off) + " " + itoa(s.Len) + " 0\n")
		off += s.Len
	}
	writeFile(t, prefix+".ann", ann.String())
	writeFile(t, prefix+".amb", itoa(total)+" "+itoa(int64(len(seqs)))+" 0\n")
	writeFile(t, prefix+".pac", strings.Repeat("x", int(total/4+2)))
	writeFile(t, prefix+".bwt", "x")
	writeFile(t, prefix+".sa", "x")
}

func itoa(n int64) string { return strconv.FormatInt(n, 10) }

func TestReadFai(t *testing.T) {
	dir := t.TempDir()
	good := filepath.Join(dir, "g.fai")
	writeFile(t, good, "chr1\t1003\t16\t60\t61\nchr2\t2000\t1042\t60\t61\n")
	seqs, err := ReadFai(good)
	if err != nil || len(seqs) != 2 || seqs[1] != (FaiSeq{"chr2", 2000}) {
		t.Fatalf("ReadFai = %v, %v", seqs, err)
	}
	for name, content := range map[string]string{
		"empty":     "",
		"truncated": "chr1\t1003\t16\t60\t61\nchr2\t20",
		"not fai":   ">chr1\nACGT\n",
	} {
		p := filepath.Join(dir, name)
		writeFile(t, p, content)
		if _, err := ReadFai(p); err == nil {
			t.Errorf("%s: ReadFai accepted a corrupt index", name)
		}
	}
}

func TestDictProblem(t *testing.T) {
	dir := t.TempDir()
	dict := filepath.Join(dir, "g.dict")
	hdr := "@HD\tVN:1.6\n"
	sq := func(n, l string) string { return "@SQ\tSN:" + n + "\tLN:" + l + "\tM5:x\tUR:file:g.fa\n" }
	writeFile(t, dict, hdr+sq("chr1", "1003")+sq("chr2", "2000")+sq("chrN", "517"))
	if p := dictProblem(dict, testSeqs); p != "ok" {
		t.Fatalf("good dict: %s", p)
	}
	writeFile(t, dict, hdr+sq("chr1", "1003")+sq("chr2", "2001")+sq("chrN", "517"))
	if p := dictProblem(dict, testSeqs); !strings.Contains(p, "chr2 is 2001 bp") {
		t.Errorf("wrong length: %s", p)
	}
	writeFile(t, dict, hdr+sq("chr1", "1003")+sq("chr2", "2000"))
	if p := dictProblem(dict, testSeqs); !strings.Contains(p, "2 sequences") {
		t.Errorf("truncated: %s", p)
	}
	if p := dictProblem(filepath.Join(dir, "none.dict"), testSeqs); p != "missing" {
		t.Errorf("missing: %s", p)
	}
}

func TestCompareSeqsSubset(t *testing.T) {
	// bowtie2 drops empty and all-N sequences, so its list may skip some.
	if p := compareSeqs([]FaiSeq{{"chr1", 1003}, {"chrN", 517}}, testSeqs, true); p != "" {
		t.Errorf("subset rejected: %s", p)
	}
	if p := compareSeqs([]FaiSeq{{"chrN", 517}, {"chr1", 1003}}, testSeqs, true); p == "" {
		t.Error("out-of-order subset accepted")
	}
	if p := compareSeqs([]FaiSeq{{"chr1", 1003}}, testSeqs, false); p == "" {
		t.Error("short list accepted without subset")
	}
}

func TestBwaIndexProblem(t *testing.T) {
	dir := t.TempDir()
	ref := filepath.Join(dir, "g.fa")
	bwa := alignerIndexes("bwa-mem")
	mem2 := alignerIndexes("bwa-mem2")

	if p := indexProblem(ref, bwa, testSeqs); p != "missing" {
		t.Fatalf("no files: %q", p)
	}
	writeBwaIndex(t, ref, testSeqs)
	if p := indexProblem(ref, bwa, testSeqs); p != "" {
		t.Fatalf("good bwa index: %s", p)
	}
	// Only the files shared with bwa: bwa-mem2's own index was never built.
	if p := indexProblem(ref, mem2, testSeqs); p != "missing" {
		t.Errorf("bwa-mem2 with only shared files: %q", p)
	}
	writeFile(t, ref+".0123", strings.Repeat("x", int(2*totalLen(testSeqs))))
	writeFile(t, ref+".bwt.2bit.64", "x")
	if p := indexProblem(ref, mem2, testSeqs); p != "" {
		t.Errorf("good bwa-mem2 index: %s", p)
	}
	writeFile(t, ref+".0123", "short")
	if p := indexProblem(ref, mem2, testSeqs); !strings.Contains(p, ".0123") {
		t.Errorf("short .0123: %q", p)
	}

	os.Remove(ref + ".sa")
	if p := indexProblem(ref, bwa, testSeqs); p != "incomplete (no .sa)" {
		t.Errorf("no .sa: %q", p)
	}
	writeFile(t, ref+".sa", "x")

	ann, _ := os.ReadFile(ref + ".ann")
	writeFile(t, ref+".ann", string(ann[:len(ann)/2]))
	if p := indexProblem(ref, bwa, testSeqs); !strings.Contains(p, "ends after") {
		t.Errorf("truncated .ann: %q", p)
	}

	// An index of a different assembly under the same file name.
	other := []FaiSeq{{"chr1", 1003}, {"chr2", 1999}, {"chrN", 517}}
	writeBwaIndex(t, ref, other)
	if p := indexProblem(ref, bwa, testSeqs); !strings.HasPrefix(p, "corrupt") {
		t.Errorf("other assembly: %q", p)
	}
}

func mmiBytes(seqs []FaiSeq) []byte {
	var b bytes.Buffer
	b.WriteString("MMI\x02")
	binary.Write(&b, binary.LittleEndian, [5]uint32{10, 19, 14, uint32(len(seqs)), 0})
	for _, s := range seqs {
		b.WriteByte(byte(len(s.Name)))
		b.WriteString(s.Name)
		binary.Write(&b, binary.LittleEndian, uint32(s.Len))
	}
	b.WriteString("rest of the index")
	return b.Bytes()
}

func TestCheckMmi(t *testing.T) {
	dir := t.TempDir()
	mmi := filepath.Join(dir, "g.fa.HIFI.mmi")
	os.WriteFile(mmi, mmiBytes(testSeqs), 0o644)
	if p := checkMmi(mmi, testSeqs); p != "" {
		t.Fatalf("good mmi: %s", p)
	}
	// A multi-part index: the first part holds the leading sequences.
	os.WriteFile(mmi, mmiBytes(testSeqs[:2]), 0o644)
	if p := checkMmi(mmi, testSeqs); p != "" {
		t.Errorf("first part of a split index: %s", p)
	}
	os.WriteFile(mmi, mmiBytes([]FaiSeq{{"chr1", 1003}, {"chr2", 7}}), 0o644)
	if p := checkMmi(mmi, testSeqs); !strings.Contains(p, "chr2 is 7 bp") {
		t.Errorf("wrong length: %q", p)
	}
	full := mmiBytes(testSeqs)
	os.WriteFile(mmi, full[:30], 0o644)
	if p := checkMmi(mmi, testSeqs); !strings.Contains(p, "truncated") {
		t.Errorf("truncated: %q", p)
	}
	os.WriteFile(mmi, []byte("junk\n"), 0o644)
	if p := checkMmi(mmi, testSeqs); !strings.Contains(p, "not a minimap2 index") {
		t.Errorf("junk: %q", p)
	}
}

func TestPrepareFastaForRejectsUnknownAligner(t *testing.T) {
	if err := PrepareFastaFor("g.fa", []string{"bwa"}, 1, false); err == nil || !strings.Contains(err.Error(), "unsupported aligner") {
		t.Errorf("err = %v", err)
	}
	if got := IndexesForAligner("pbmm2"); got != nil {
		t.Errorf("IndexesForAligner(pbmm2) = %v", got)
	}
}
