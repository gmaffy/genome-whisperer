package utils

import (
	"bufio"
	"bytes"
	"compress/flate"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"time"

	"github.com/biogo/hts/bgzf"
	"github.com/schollz/progressbar/v3"
)

// IncludeEFFMode controls whether VariantsToTable writes a raw EFF column.
type IncludeEFFMode int

const (
	// EFFAuto emits EFF whenever ##INFO=<ID=EFF,...> is declared in the VCF
	// header (default for standalone VariantsToTable and annotation helpers).
	EFFAuto IncludeEFFMode = iota
	// EFFAlways always writes an EFF column (filling "NA" when absent).
	EFFAlways
	// EFFNever omits EFF regardless of header declarations (used by GoBSAseq).
	EFFNever
)

// VariantsToTableOptions configures the Go streaming VCF-to-TSV converter.
type VariantsToTableOptions struct {
	// BSAseq emits per-sample AD, DP, and GQ columns alongside GT.
	BSAseq bool
	// EFFMode controls whether INFO/EFF is included (default EFFAuto).
	EFFMode IncludeEFFMode
	// IncludeFiltered keeps records whose FILTER column is not PASS or "."
	// (default false, matching `gatk VariantsToTable` without --show-filtered).
	IncludeFiltered bool
	// ShowBar displays a streaming progress bar on stderr/terminal.
	ShowBar bool
	// OmitHeader suppresses the TSV header line (useful when streaming
	// non-first shards for scatter-gather concatenation).
	OmitHeader bool
	// EFFExpand, when non-nil, replaces the raw EFF column with parsed columns
	// named by EFFExpandHeader. Those columns are appended after all sample
	// columns (matching the layout splitEffColumns produces), so callers can
	// stream straight to the split table without a raw-EFF intermediate.
	// EFFExpand receives the record's raw EFF value ("NA" when absent) and must
	// append exactly len(EFFExpandHeader) tab-separated values, without a
	// leading tab. EFFMode is ignored when EFFExpand is set.
	EFFExpand       func(dst, eff []byte) []byte
	EFFExpandHeader []string
	// AnnExpand, when non-nil, takes precedence over EFFExpand/EFFMode and
	// receives both INFO/ANN and INFO/EFF (nil when absent) along with the
	// record's split ALT alleles so callers can parse standard VCF ANN entries
	// with allele-aware selection and fall back seamlessly to legacy EFF.
	AnnExpand       func(dst, ann, eff []byte, alts [][]byte) []byte
	AnnExpandHeader []string
}

// DefaultTablePath derives the default output TSV path for a VCF input.
// When outDir is non-empty, the TSV is placed inside outDir; otherwise beside vcfPath.
func DefaultTablePath(vcfPath, outDir string) (string, error) {
	base := filepath.Base(vcfPath)
	lower := strings.ToLower(base)
	var stem string
	switch {
	case strings.HasSuffix(lower, ".vcf.gz"):
		stem = base[:len(base)-len(".vcf.gz")]
	case strings.HasSuffix(lower, ".vcf"):
		stem = base[:len(base)-len(".vcf")]
	default:
		return "", fmt.Errorf("input %q must end with .vcf or .vcf.gz", vcfPath)
	}
	dir := outDir
	if dir == "" {
		dir = filepath.Dir(vcfPath)
	}
	return filepath.Join(dir, stem+".tsv"), nil
}

// OpenVCFReader opens a plain .vcf, BGZF .vcf.gz (parallel decompression), or
// standard gzip .vcf.gz for streaming reads.
func OpenVCFReader(path string) (io.Reader, func(), error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, nil, err
	}
	var peek [18]byte
	n, _ := io.ReadFull(f, peek[:])
	if _, err := f.Seek(0, io.SeekStart); err != nil {
		f.Close()
		return nil, nil, err
	}

	isGzip := n >= 2 && peek[0] == 0x1f && peek[1] == 0x8b
	isBGZF := isGzip && n >= 16 && peek[3]&4 != 0 && peek[12] == 'B' && peek[13] == 'C'

	switch {
	case isBGZF:
		threads := max(1, runtime.GOMAXPROCS(0)/2)
		if threads > 8 {
			threads = 8
		}
		bz, err := bgzf.NewReader(f, threads)
		if err != nil {
			f.Close()
			return nil, nil, fmt.Errorf("open bgzf %s: %w", path, err)
		}
		return bz, func() { _ = bz.Close(); _ = f.Close() }, nil
	case isGzip:
		gz, err := gzip.NewReader(f)
		if err != nil {
			f.Close()
			return nil, nil, fmt.Errorf("open gzip %s: %w", path, err)
		}
		return gz, func() { _ = gz.Close(); _ = f.Close() }, nil
	default:
		return f, func() { _ = f.Close() }, nil
	}
}

// VariantsToTableFile streams vcfPath to outTsvPath atomically (via <outTsvPath>.tmp).
func VariantsToTableFile(vcfPath, outTsvPath string, opts VariantsToTableOptions) error {
	r, cleanup, err := OpenVCFReader(vcfPath)
	if err != nil {
		return fmt.Errorf("opening %s: %w", vcfPath, err)
	}
	defer cleanup()

	if err := os.MkdirAll(filepath.Dir(outTsvPath), 0755); err != nil {
		return fmt.Errorf("creating output directory for %s: %w", outTsvPath, err)
	}

	tmpPath := outTsvPath + ".tmp"
	_ = os.Remove(tmpPath)

	out, err := os.Create(tmpPath)
	if err != nil {
		return fmt.Errorf("creating %s: %w", tmpPath, err)
	}

	if err := VariantsToTableStream(r, out, opts); err != nil {
		_ = out.Close()
		_ = os.Remove(tmpPath)
		return err
	}
	if err := out.Close(); err != nil {
		_ = os.Remove(tmpPath)
		return fmt.Errorf("closing %s: %w", tmpPath, err)
	}
	if err := os.Rename(tmpPath, outTsvPath); err != nil {
		_ = os.Remove(tmpPath)
		return fmt.Errorf("renaming %s to %s: %w", tmpPath, outTsvPath, err)
	}
	return nil
}

// StreamVCFToBGZFAndTable reads uncompressed VCF text from r (such as snpEff
// stdout) and simultaneously writes a parallel-BGZF-compressed VCF to
// outBgzfPath (tracking exact BGZF virtual offsets for single-pass .tbi
// generation) and a tabular TSV to outTsvPath in one pass. Both outputs are
// staged in .tmp files and only renamed on clean completion; the caller must
// only call commit once any upstream producer process has also exited cleanly.
func StreamVCFToBGZFAndTable(r io.Reader, outBgzfPath, outTsvPath string, opts VariantsToTableOptions) (commit func(indexVcf bool, verbose bool) error, abort func(), err error) {
	if err := os.MkdirAll(filepath.Dir(outBgzfPath), 0755); err != nil {
		return nil, nil, err
	}
	if err := os.MkdirAll(filepath.Dir(outTsvPath), 0755); err != nil {
		return nil, nil, err
	}

	tmpVcf := strings.TrimSuffix(outBgzfPath, ".vcf.gz") + ".tmp.vcf.gz"
	if tmpVcf == outBgzfPath+".tmp.vcf.gz" && !strings.HasSuffix(outBgzfPath, ".vcf.gz") {
		tmpVcf = outBgzfPath + ".tmp"
	}
	tmpTsv := outTsvPath + ".tmp"

	abort = func() {
		for _, ext := range []string{"", ".tbi", ".csi"} {
			_ = os.Remove(tmpVcf + ext)
		}
		_ = os.Remove(tmpTsv)
	}
	abort()

	vcfFile, err := os.Create(tmpVcf)
	if err != nil {
		return nil, nil, fmt.Errorf("creating %s: %w", tmpVcf, err)
	}
	tsvFile, err := os.Create(tmpTsv)
	if err != nil {
		_ = vcfFile.Close()
		abort()
		return nil, nil, fmt.Errorf("creating %s: %w", tmpTsv, err)
	}

	vcfBuf := bufio.NewWriterSize(vcfFile, 1<<20)
	bgzfWorkers := max(1, runtime.GOMAXPROCS(0)/2)
	if bgzfWorkers > 8 {
		bgzfWorkers = 8
	}
	bgzfW := NewBGZFWriterPool(vcfBuf, flate.DefaultCompression, bgzfWorkers)

	entries, needCSI, streamErr := variantsToTableCore(r, tsvFile, bgzfW, opts)

	bgzfCloseErr := bgzfW.Close()
	vcfFlushErr := vcfBuf.Flush()
	vcfCloseErr := vcfFile.Close()
	tsvCloseErr := tsvFile.Close()

	for _, e := range []error{streamErr, bgzfCloseErr, vcfFlushErr, vcfCloseErr, tsvCloseErr} {
		if e != nil {
			abort()
			return nil, nil, e
		}
	}

	commit = func(indexVcf bool, verbose bool) error {
		if indexVcf {
			if err := writeOrBuildIndex(tmpVcf, bgzfW, entries, needCSI, verbose); err != nil {
				abort()
				return fmt.Errorf("indexing %s: %w", outBgzfPath, err)
			}
		}
		for _, ext := range []string{".tbi", ".csi"} {
			_ = os.Remove(outBgzfPath + ext)
			if _, sErr := os.Stat(tmpVcf + ext); sErr == nil {
				if rErr := os.Rename(tmpVcf+ext, outBgzfPath+ext); rErr != nil {
					abort()
					return rErr
				}
			}
		}
		if err := os.Rename(tmpVcf, outBgzfPath); err != nil {
			abort()
			return err
		}
		if err := os.Rename(tmpTsv, outTsvPath); err != nil {
			abort()
			return err
		}
		return nil
	}
	return commit, abort, nil
}

// writeOrBuildIndex writes a single-pass in-memory .tbi from recorded BGZF
// virtual offsets (zero post-read). When coordinates exceed 2^29 bp (needCSI)
// or in-memory TBI fails (e.g. unsorted contigs), it falls back to external
// bcftools/tabix indexing and returns an error if indexing still fails.
func writeOrBuildIndex(vcfGz string, bw *BGZFWriter, entries []TabixIndexEntry, needCSI, verbose bool) error {
	if !needCSI {
		if err := WriteTabix(vcfGz+".tbi", bw, entries); err == nil {
			return nil
		}
		_ = os.Remove(vcfGz + ".tbi")
		return indexCompressedVcfStrict(vcfGz, false, verbose)
	}
	return indexCompressedVcfStrict(vcfGz, true, verbose)
}

// indexCompressedVcfStrict indexes vcfGz with bcftools (falling back to tabix),
// returning a non-nil error if no index could be produced.
func indexCompressedVcfStrict(vcfGz string, forceCSI, verbose bool) error {
	var lastErr error
	if _, err := exec.LookPath("bcftools"); err == nil {
		if !forceCSI {
			if err := RunExec(verbose, "bcftools", "index", "--tbi", "--force", vcfGz); err == nil {
				return nil
			} else {
				lastErr = err
				_ = os.Remove(vcfGz + ".tbi")
			}
		}
		if err := RunExec(verbose, "bcftools", "index", "--csi", "--force", vcfGz); err == nil {
			return nil
		} else {
			lastErr = err
			_ = os.Remove(vcfGz + ".csi")
		}
	}
	if _, err := exec.LookPath("tabix"); err == nil {
		if !forceCSI {
			if err := RunExec(verbose, "tabix", "-f", "-p", "vcf", vcfGz); err == nil {
				return nil
			} else {
				lastErr = err
				_ = os.Remove(vcfGz + ".tbi")
			}
		}
		if err := RunExec(verbose, "tabix", "-f", "-C", "-p", "vcf", vcfGz); err == nil {
			return nil
		} else {
			lastErr = err
			_ = os.Remove(vcfGz + ".csi")
		}
	}
	if lastErr != nil {
		return lastErr
	}
	return fmt.Errorf("neither bcftools nor tabix found on PATH to index %s", vcfGz)
}

// VariantsToTableStream reads VCF lines from r and writes a GATK
// VariantsToTable-compatible TSV to w.
func VariantsToTableStream(r io.Reader, w io.Writer, opts VariantsToTableOptions) error {
	_, _, err := variantsToTableCore(r, w, nil, opts)
	return err
}

func variantsToTableCore(r io.Reader, w io.Writer, bgzfW *BGZFWriter, opts VariantsToTableOptions) ([]TabixIndexEntry, bool, error) {
	br := bufio.NewReaderSize(r, 4<<20)
	bw := bufio.NewWriterSize(w, 4<<20)

	var (
		headerHasEFF bool
		samples      []string
		sawChromLine bool
		lineBuf      []byte
		rawNL        []byte
		lineNum      int
	)

	writeRawToBGZF := func(line []byte) error {
		if bgzfW == nil {
			return nil
		}
		rawNL = append(rawNL[:0], line...)
		rawNL = append(rawNL, '\n')
		_, err := bgzfW.Write(rawNL)
		return err
	}

	// ── 1. Parse VCF header ──────────────────────────────────────────────────
	for {
		var err error
		lineBuf, err = readVCFLine(br, lineBuf[:0])
		if len(lineBuf) > 0 {
			lineNum++
			if wErr := writeRawToBGZF(lineBuf); wErr != nil {
				return nil, false, fmt.Errorf("writing VCF header line %d to BGZF: %w", lineNum, wErr)
			}
			switch {
			case bytes.HasPrefix(lineBuf, []byte("##")):
				if bytes.HasPrefix(lineBuf, []byte("##INFO=<")) && infoDeclaresID(lineBuf[len("##INFO=<"):], "EFF") {
					headerHasEFF = true
				}
			case bytes.HasPrefix(lineBuf, []byte("#CHROM")):
				cols := strings.Split(string(lineBuf), "\t")
				if len(cols) < 8 {
					return nil, false, fmt.Errorf("malformed #CHROM header line (got %d columns, need >= 8)", len(cols))
				}
				if len(cols) > 9 {
					samples = cols[9:]
				}
				sawChromLine = true
			default:
				return nil, false, fmt.Errorf("VCF record encountered at line %d before #CHROM header", lineNum)
			}
		}
		if sawChromLine {
			break
		}
		if err != nil {
			if err == io.EOF {
				return nil, false, fmt.Errorf("VCF stream ended before #CHROM header line")
			}
			return nil, false, fmt.Errorf("reading VCF header: %w", err)
		}
	}

	emitEFF := false
	switch opts.EFFMode {
	case EFFAlways:
		emitEFF = true
	case EFFNever:
		emitEFF = false
	default:
		emitEFF = headerHasEFF
	}
	expandAnn := opts.AnnExpand != nil
	expandEFF := !expandAnn && opts.EFFExpand != nil
	var expandHeader []string
	if expandAnn {
		if len(opts.AnnExpandHeader) == 0 {
			return nil, false, fmt.Errorf("AnnExpand requires AnnExpandHeader")
		}
		expandHeader = opts.AnnExpandHeader
		emitEFF = false
	} else if expandEFF {
		if len(opts.EFFExpandHeader) == 0 {
			return nil, false, fmt.Errorf("EFFExpand requires EFFExpandHeader")
		}
		expandHeader = opts.EFFExpandHeader
		emitEFF = false
	}

	// ── 2. Write TSV header ──────────────────────────────────────────────────
	if !opts.OmitHeader {
		var hdr bytes.Buffer
		hdr.WriteString("CHROM\tPOS\tREF\tALT\tQUAL\tTYPE")
		if emitEFF {
			hdr.WriteString("\tEFF")
		}
		for _, s := range samples {
			hdr.WriteByte('\t')
			hdr.WriteString(s)
			hdr.WriteString(".GT")
			if opts.BSAseq {
				hdr.WriteByte('\t')
				hdr.WriteString(s)
				hdr.WriteString(".AD\t")
				hdr.WriteString(s)
				hdr.WriteString(".DP\t")
				hdr.WriteString(s)
				hdr.WriteString(".GQ")
			}
		}
		for _, h := range expandHeader {
			hdr.WriteByte('\t')
			hdr.WriteString(h)
		}
		hdr.WriteByte('\n')
		if _, err := bw.Write(hdr.Bytes()); err != nil {
			return nil, false, fmt.Errorf("writing TSV header: %w", err)
		}
	}

	// ── 3. Stream records ────────────────────────────────────────────────────
	var bar *progressbar.ProgressBar
	if opts.ShowBar {
		bar = NewBar(-1, "Converting VCF to table", progressbar.OptionThrottle(65*time.Millisecond))
	}

	var (
		cols       = make([][]byte, 9)
		alts       = make([][]byte, 0, 8)
		rowBuf     = make([]byte, 0, 4096)
		cachedFmt  []byte
		gtIdx      = -1
		adIdx      = -1
		dpIdx      = -1
		gqIdx      = -1
		numSamples = len(samples)
		entries    []TabixIndexEntry
		needCSI    bool
		chromCache = map[string]string{}
	)
	internChrom := func(b []byte) string {
		if s, ok := chromCache[string(b)]; ok {
			return s
		}
		s := string(b)
		if len(chromCache) < 1<<16 {
			chromCache[s] = s
		}
		return s
	}

	for {
		var readErr error
		lineBuf, readErr = readVCFLine(br, lineBuf[:0])
		if len(lineBuf) > 0 {
			if lineBuf[0] == '#' {
				if wErr := writeRawToBGZF(lineBuf); wErr != nil {
					return nil, false, fmt.Errorf("writing VCF comment to BGZF: %w", wErr)
				}
			} else {
				lineNum++
				hasFmt, samplesRest, ok := splitVCFFixedCols(lineBuf, cols)
				if !ok {
					return nil, false, fmt.Errorf("malformed VCF record at line %d: fewer than 8 tab-delimited columns", lineNum)
				}

				// Write every record (including filtered ones) to BGZF and
				// capture exact virtual offsets for single-pass .tbi indexing.
				if bgzfW != nil {
					rawNL = append(rawNL[:0], lineBuf...)
					rawNL = append(rawNL, '\n')
					pos, pErr := strconv.ParseInt(string(cols[1]), 10, 64)
					if pErr != nil || pos < 1 {
						needCSI = true
						entries = nil
					}
					beg := int(pos) - 1
					end := beg + len(cols[3])
					if end <= beg {
						end = beg + 1
					}
					if !needCSI && end > TBIMaxPos {
						needCSI = true
						entries = nil
					}
					if needCSI {
						if _, wErr := bgzfW.Write(rawNL); wErr != nil {
							return nil, false, fmt.Errorf("writing VCF record %d to BGZF: %w", lineNum, wErr)
						}
					} else {
						bgzfW.Reserve(len(rawNL))
						begV := bgzfW.Pos()
						if _, wErr := bgzfW.Write(rawNL); wErr != nil {
							return nil, false, fmt.Errorf("writing VCF record %d to BGZF: %w", lineNum, wErr)
						}
						entries = append(entries, TabixIndexEntry{
							Chrom: internChrom(cols[0]),
							Beg:   beg,
							End:   end,
							BegV:  begV,
							EndV:  bgzfW.Pos(),
						})
					}
				}

				// Match gatk VariantsToTable default: skip filtered records unless IncludeFiltered.
				if !opts.IncludeFiltered {
					flt := cols[6]
					if len(flt) > 0 && !bytes.Equal(flt, []byte("PASS")) && !bytes.Equal(flt, []byte(".")) {
						if readErr != nil {
							if readErr == io.EOF {
								break
							}
							return nil, false, fmt.Errorf("reading VCF at line %d: %w", lineNum, readErr)
						}
						continue
					}
				}

				alts = splitCommaAlts(cols[4], alts[:0])
				varType := determineVariantType(cols[3], alts)

				rowBuf = rowBuf[:0]
				// CHROM, POS, REF, ALT, QUAL, TYPE
				rowBuf = append(rowBuf, cols[0]...)
				rowBuf = append(rowBuf, '\t')
				rowBuf = append(rowBuf, cols[1]...)
				rowBuf = append(rowBuf, '\t')
				rowBuf = append(rowBuf, cols[3]...)
				rowBuf = append(rowBuf, '\t')
				if len(cols[4]) == 0 || (len(cols[4]) == 1 && cols[4][0] == '.') {
					rowBuf = append(rowBuf, "NA"...)
				} else {
					rowBuf = append(rowBuf, cols[4]...)
				}
				rowBuf = append(rowBuf, '\t')
				if len(cols[5]) == 0 || (len(cols[5]) == 1 && cols[5][0] == '.') {
					rowBuf = append(rowBuf, "NA"...)
				} else {
					rowBuf = append(rowBuf, cols[5]...)
				}
				rowBuf = append(rowBuf, '\t')
				rowBuf = append(rowBuf, varType...)

				var annVal, effVal []byte
				if expandAnn {
					annVal, effVal = extractAnnAndEff(cols[7])
				} else if emitEFF || expandEFF {
					effVal = extractInfoTagValue(cols[7], "EFF")
					if len(effVal) == 0 || (len(effVal) == 1 && effVal[0] == '.') {
						effVal = naBytes
					}
				}
				if emitEFF {
					rowBuf = append(rowBuf, '\t')
					rowBuf = append(rowBuf, effVal...)
				}

				if numSamples > 0 {
					if hasFmt {
						if !bytes.Equal(cols[8], cachedFmt) {
							cachedFmt = append(cachedFmt[:0], cols[8]...)
							gtIdx, adIdx, dpIdx, gqIdx = resolveFormatIndices(cachedFmt, opts.BSAseq)
						}
					} else {
						cachedFmt = cachedFmt[:0]
						gtIdx, adIdx, dpIdx, gqIdx = -1, -1, -1, -1
					}

					rem := samplesRest
					for range numSamples {
						var scol []byte
						if len(rem) > 0 {
							tab := bytes.IndexByte(rem, '\t')
							if tab >= 0 {
								scol = rem[:tab]
								rem = rem[tab+1:]
							} else {
								scol = rem
								rem = nil
							}
						}

						rowBuf = append(rowBuf, '\t')
						rawGT := subfieldAt(scol, gtIdx)
						rowBuf = appendDecodedGT(rowBuf, rawGT, cols[3], alts)

						if opts.BSAseq {
							rowBuf = append(rowBuf, '\t')
							rowBuf = appendMissingAsNA(rowBuf, subfieldAt(scol, adIdx))
							rowBuf = append(rowBuf, '\t')
							rowBuf = appendMissingAsNA(rowBuf, subfieldAt(scol, dpIdx))
							rowBuf = append(rowBuf, '\t')
							rowBuf = appendMissingAsNA(rowBuf, subfieldAt(scol, gqIdx))
						}
					}
				}

				if expandAnn {
					rowBuf = append(rowBuf, '\t')
					rowBuf = opts.AnnExpand(rowBuf, annVal, effVal, alts)
				} else if expandEFF {
					rowBuf = append(rowBuf, '\t')
					rowBuf = opts.EFFExpand(rowBuf, effVal)
				}

				rowBuf = append(rowBuf, '\n')
				if _, wErr := bw.Write(rowBuf); wErr != nil {
					return nil, false, fmt.Errorf("writing TSV row at line %d: %w", lineNum, wErr)
				}
				if bar != nil {
					_ = bar.Add(1)
				}
			}
		}

		if readErr != nil {
			if readErr == io.EOF {
				break
			}
			return nil, false, fmt.Errorf("reading VCF stream at line %d: %w", lineNum, readErr)
		}
	}

	if bar != nil {
		_ = bar.Finish()
	}
	if err := bw.Flush(); err != nil {
		return nil, false, fmt.Errorf("flushing TSV output: %w", err)
	}
	return entries, needCSI, nil
}

var naBytes = []byte("NA")

func readVCFLine(br *bufio.Reader, dst []byte) ([]byte, error) {
	for {
		chunk, err := br.ReadSlice('\n')
		dst = append(dst, chunk...)
		if err == bufio.ErrBufferFull {
			continue
		}
		if n := len(dst); n > 0 && dst[n-1] == '\n' {
			dst = dst[:n-1]
			if n := len(dst); n > 0 && dst[n-1] == '\r' {
				dst = dst[:n-1]
			}
		}
		return dst, err
	}
}

func infoDeclaresID(body []byte, wantID string) bool {
	inQuote := false
	start := 0
	for i := 0; i < len(body); i++ {
		switch body[i] {
		case '\\':
			if inQuote && i+1 < len(body) {
				i++
			}
		case '"':
			inQuote = !inQuote
		case ',', '>':
			if !inQuote {
				kv := body[start:i]
				if eq := bytes.IndexByte(kv, '='); eq == 2 && string(kv[:2]) == "ID" {
					return string(kv[3:]) == wantID
				}
				start = i + 1
			}
		}
	}
	return false
}

func splitVCFFixedCols(line []byte, cols [][]byte) (hasFormat bool, samples []byte, ok bool) {
	rest := line
	for i := range 8 {
		j := bytes.IndexByte(rest, '\t')
		if j < 0 {
			if i == 7 {
				cols[7] = rest
				cols[8] = nil
				return false, nil, true
			}
			return false, nil, false
		}
		cols[i] = rest[:j]
		rest = rest[j+1:]
	}
	j := bytes.IndexByte(rest, '\t')
	if j < 0 {
		cols[8] = rest
		return true, nil, true
	}
	cols[8] = rest[:j]
	return true, rest[j+1:], true
}

func splitCommaAlts(altCol []byte, dst [][]byte) [][]byte {
	for {
		j := bytes.IndexByte(altCol, ',')
		if j < 0 {
			return append(dst, altCol)
		}
		dst = append(dst, altCol[:j])
		altCol = altCol[j+1:]
	}
}

// determineVariantType reproduces htsjdk VariantContext.Type classification
// ("SNP", "INDEL", "MNP", "MIXED", "SYMBOLIC", "NO_VARIATION").
func determineVariantType(ref []byte, alts [][]byte) string {
	const (
		kindNone = iota
		kindSNP
		kindMNP
		kindIndel
		kindSymbolic
	)
	refLen := len(ref)
	overall := kindNone

	for _, a := range alts {
		if len(a) == 0 || (len(a) == 1 && a[0] == '.') || bytes.Equal(a, []byte("<NON_REF>")) {
			continue
		}
		var k int
		switch {
		case a[0] == '<' || bytes.IndexByte(a, '[') >= 0 || bytes.IndexByte(a, ']') >= 0:
			k = kindSymbolic
		case len(a) == 1 && a[0] == '*':
			k = kindIndel
		case len(a) != refLen:
			k = kindIndel
		case refLen == 1:
			k = kindSNP
		default:
			k = kindMNP
		}
		if overall == kindNone {
			overall = k
		} else if overall != k {
			return "MIXED"
		}
	}

	switch overall {
	case kindSNP:
		return "SNP"
	case kindIndel:
		return "INDEL"
	case kindMNP:
		return "MNP"
	case kindSymbolic:
		return "SYMBOLIC"
	default:
		return "NO_VARIATION"
	}
}

func extractInfoTagValue(info []byte, key string) []byte {
	if len(info) == 0 || (len(info) == 1 && info[0] == '.') {
		return nil
	}
	for len(info) > 0 {
		j := bytes.IndexByte(info, ';')
		kv := info
		if j >= 0 {
			kv = info[:j]
			info = info[j+1:]
		} else {
			info = nil
		}
		eq := bytes.IndexByte(kv, '=')
		if eq == len(key) && string(kv[:eq]) == key {
			return kv[eq+1:]
		}
	}
	return nil
}

// extractAnnAndEff scans INFO once to retrieve both ANN and EFF values (nil if absent).
func extractAnnAndEff(info []byte) (ann, eff []byte) {
	if len(info) == 0 || (len(info) == 1 && info[0] == '.') {
		return nil, nil
	}
	for len(info) > 0 {
		j := bytes.IndexByte(info, ';')
		kv := info
		if j >= 0 {
			kv = info[:j]
			info = info[j+1:]
		} else {
			info = nil
		}
		eq := bytes.IndexByte(kv, '=')
		if eq != 3 {
			continue
		}
		switch string(kv[:3]) {
		case "ANN":
			ann = kv[4:]
		case "EFF":
			eff = kv[4:]
		}
		if ann != nil && eff != nil {
			return ann, eff
		}
	}
	return ann, eff
}

func resolveFormatIndices(format []byte, bsaseq bool) (gtIdx, adIdx, dpIdx, gqIdx int) {
	gtIdx, adIdx, dpIdx, gqIdx = -1, -1, -1, -1
	for idx := 0; ; idx++ {
		j := bytes.IndexByte(format, ':')
		tok := format
		if j >= 0 {
			tok = format[:j]
		}
		switch string(tok) {
		case "GT":
			if gtIdx < 0 {
				gtIdx = idx
			}
		case "AD":
			if bsaseq && adIdx < 0 {
				adIdx = idx
			}
		case "DP":
			if bsaseq && dpIdx < 0 {
				dpIdx = idx
			}
		case "GQ":
			if bsaseq && gqIdx < 0 {
				gqIdx = idx
			}
		}
		if j < 0 {
			return gtIdx, adIdx, dpIdx, gqIdx
		}
		format = format[j+1:]
	}
}

func subfieldAt(col []byte, idx int) []byte {
	if idx < 0 || len(col) == 0 {
		return nil
	}
	cur := col
	for range idx {
		c := bytes.IndexByte(cur, ':')
		if c < 0 {
			return nil
		}
		cur = cur[c+1:]
	}
	if c := bytes.IndexByte(cur, ':'); c >= 0 {
		return cur[:c]
	}
	return cur
}

func appendMissingAsNA(dst, val []byte) []byte {
	if len(val) == 0 || (len(val) == 1 && val[0] == '.') {
		return append(dst, "NA"...)
	}
	return append(dst, val...)
}

// appendDecodedGT converts a VCF numeric genotype (e.g. "0/1", "1|1", "./.", ".")
// into GATK VariantsToTable base-allele form (e.g. "A/G", "G|G", "./.", "./.").
func appendDecodedGT(dst, rawGT, ref []byte, alts [][]byte) []byte {
	if len(rawGT) == 0 || (len(rawGT) == 1 && rawGT[0] == '.') {
		return append(dst, "./."...)
	}

	first := true
	cur := rawGT
	for {
		sepIdx := -1
		var sep byte
		for i, b := range cur {
			if b == '/' || b == '|' {
				sepIdx = i
				sep = b
				break
			}
		}
		tok := cur
		if sepIdx >= 0 {
			tok = cur[:sepIdx]
		}
		if !first {
			dst = append(dst, sepByte(rawGT, cur, sepIdx))
		}
		first = false

		if len(tok) == 0 || (len(tok) == 1 && tok[0] == '.') {
			dst = append(dst, '.')
		} else {
			alleleNum, ok := parseAlleleIndex(tok)
			switch {
			case !ok:
				dst = append(dst, '.')
			case alleleNum == 0:
				dst = append(dst, ref...)
			case alleleNum-1 < len(alts):
				dst = append(dst, alts[alleleNum-1]...)
			default:
				dst = append(dst, '.')
			}
		}

		if sepIdx < 0 {
			break
		}
		_ = sep
		cur = cur[sepIdx+1:]
	}
	return dst
}

// sepByte returns the separator character ('/' or '|') immediately preceding cur
// inside rawGT.
func sepByte(rawGT, cur []byte, _ int) byte {
	offset := len(rawGT) - len(cur)
	if offset > 0 {
		return rawGT[offset-1]
	}
	return '/'
}

func parseAlleleIndex(tok []byte) (int, bool) {
	if len(tok) == 0 {
		return 0, false
	}
	n := 0
	for _, ch := range tok {
		if ch < '0' || ch > '9' {
			return 0, false
		}
		n = n*10 + int(ch-'0')
	}
	return n, true
}
