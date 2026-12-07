package annotation

import (
	"bufio"
	"bytes"
	"fmt"
	"io"
	"math"
	"os"
	"sort"
	"strconv"
	"strings"
	"time"

	"github.com/fatih/color"
	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/schollz/progressbar/v3"
)

type prgEntry struct {
	percIdent    string
	matchLenQlen string
	eval         string
	evalVal      float64
	hasEval      bool
	bitscoreVal  float64
	hasBitscore  bool
}

// isBetterPrgHit reports whether candidate should replace existing for the same
// QseqID: lower numeric E-value wins, breaking ties on higher numeric Bitscore,
// and keeping the first-seen row on a full tie.
func isBetterPrgHit(cand, prev prgEntry) bool {
	if cand.hasEval && prev.hasEval {
		if cand.evalVal != prev.evalVal {
			return cand.evalVal < prev.evalVal
		}
		if cand.hasBitscore && prev.hasBitscore {
			return cand.bitscoreVal > prev.bitscoreVal
		}
		return false
	}
	if cand.hasEval != prev.hasEval {
		return cand.hasEval
	}
	if cand.hasBitscore && prev.hasBitscore {
		return cand.bitscoreVal > prev.bitscoreVal
	}
	return false
}

func parseValidFloat(s string) (float64, bool) {
	v, err := strconv.ParseFloat(s, 64)
	if err != nil || math.IsNaN(v) || math.IsInf(v, 0) {
		return 0, false
	}
	return v, true
}

func isValidLookupID(s string) bool {
	return s != "" && s != "." && s != "NA"
}

// readPrgBlastFile reads a PRG BLAST TSV keyed by QseqID. When duplicate
// QseqIDs appear (e.g. a raw multi-hit BLAST table), the best hit is retained
// by lowest numeric Eval and highest Bitscore.
func readPrgBlastFile(prgBlastFile string) (map[string]prgEntry, error) {
	prgFile, err := os.Open(prgBlastFile)
	if err != nil {
		return nil, fmt.Errorf("failed to open PRG blast file %s: %w", prgBlastFile, err)
	}
	defer prgFile.Close()

	br := bufio.NewReaderSize(prgFile, 1<<20)
	var lineBuf []byte
	var headerLine string
	for {
		var rErr error
		lineBuf, rErr = readRawLine(br, lineBuf[:0])
		if len(bytes.TrimSpace(lineBuf)) > 0 {
			headerLine = string(lineBuf)
			break
		}
		if rErr != nil {
			if rErr == io.EOF {
				return nil, fmt.Errorf("PRG blast file %s is empty", prgBlastFile)
			}
			return nil, fmt.Errorf("reading PRG blast file %s: %w", prgBlastFile, rErr)
		}
	}

	prgHeaders := strings.Split(headerLine, "\t")
	qseqIdx := -1
	percIdentIdx := -1
	lengthIdx := -1
	qlenIdx := -1
	evalIdx := -1
	bitscoreIdx := -1

	for i, h := range prgHeaders {
		switch strings.TrimSpace(h) {
		case "QseqID":
			qseqIdx = i
		case "PercIdent":
			percIdentIdx = i
		case "Length":
			lengthIdx = i
		case "Qlen":
			qlenIdx = i
		case "Eval":
			evalIdx = i
		case "Bitscore":
			bitscoreIdx = i
		}
	}

	var missingCols []string
	if qseqIdx == -1 {
		missingCols = append(missingCols, "QseqID")
	}
	if percIdentIdx == -1 {
		missingCols = append(missingCols, "PercIdent")
	}
	if lengthIdx == -1 {
		missingCols = append(missingCols, "Length")
	}
	if qlenIdx == -1 {
		missingCols = append(missingCols, "Qlen")
	}
	if evalIdx == -1 {
		missingCols = append(missingCols, "Eval")
	}
	if len(missingCols) > 0 {
		return nil, fmt.Errorf("PRG blast file missing required columns: %s", strings.Join(missingCols, ", "))
	}

	maxReqIdx := max(qseqIdx, percIdentIdx, lengthIdx, qlenIdx, evalIdx)
	prgMap := make(map[string]prgEntry)

	for {
		var rErr error
		lineBuf, rErr = readRawLine(br, lineBuf[:0])
		if len(lineBuf) > 0 && lineBuf[0] != '#' {
			fields := strings.Split(string(lineBuf), "\t")
			if len(fields) > maxReqIdx {
				qseqID := strings.TrimSpace(fields[qseqIdx])
				if isValidLookupID(qseqID) {
					evalStr := strings.TrimSpace(fields[evalIdx])
					evalVal, hasEval := parseValidFloat(evalStr)

					var bitVal float64
					var hasBit bool
					if bitscoreIdx >= 0 && bitscoreIdx < len(fields) {
						bitVal, hasBit = parseValidFloat(strings.TrimSpace(fields[bitscoreIdx]))
					}

					entry := prgEntry{
						percIdent:    strings.TrimSpace(fields[percIdentIdx]),
						matchLenQlen: strings.TrimSpace(fields[lengthIdx]) + "/" + strings.TrimSpace(fields[qlenIdx]),
						eval:         evalStr,
						evalVal:      evalVal,
						hasEval:      hasEval,
						bitscoreVal:  bitVal,
						hasBitscore:  hasBit,
					}
					if prev, exists := prgMap[qseqID]; !exists || isBetterPrgHit(entry, prev) {
						prgMap[qseqID] = entry
					}
				}
			}
		}
		if rErr != nil {
			if rErr == io.EOF {
				break
			}
			return nil, fmt.Errorf("reading PRG blast file %s: %w", prgBlastFile, rErr)
		}
	}

	return prgMap, nil
}

func isDescriptionHeaderRow(col1, col2 string) bool {
	c1 := strings.ToLower(strings.TrimSpace(col1))
	c2 := strings.ToLower(strings.TrimSpace(col2))
	// Take only the first tab-delimited column of col2 when checking header names.
	if tab := strings.IndexByte(c2, '\t'); tab >= 0 {
		c2 = strings.TrimSpace(c2[:tab])
	}
	idHeader := c1 == "gene" || c1 == "gene_id" || c1 == "geneid" || c1 == "gene_name" ||
		c1 == "transcript" || c1 == "transcript_id" || c1 == "transcriptid" ||
		c1 == "id" || c1 == "locus" || c1 == "locusname" || c1 == "qseqid"
	descHeader := c2 == "description" || c2 == "gene_description" || c2 == "desc" ||
		c2 == "gene_desc" || c2 == "function" || c2 == "functional_description" ||
		c2 == "annotation" || c2 == "product"
	return idHeader && descHeader
}

// cleanDescription normalizes a functional description string so multi-column
// text (extra tabs beyond column 2) is preserved as "; "-separated segments
// without introducing extra tab columns into the output TSV.
func cleanDescription(raw string) string {
	raw = strings.TrimSpace(raw)
	if raw == "" {
		return ""
	}
	if !strings.ContainsRune(raw, '\t') {
		return raw
	}
	parts := strings.Split(raw, "\t")
	var kept []string
	for _, p := range parts {
		if p = strings.TrimSpace(p); p != "" && p != "." && p != "-" {
			kept = append(kept, p)
		}
	}
	return strings.Join(kept, "; ")
}

// readGeneDescriptions reads a tab-separated gene_id<TAB>description file.
// Blank lines, '#'-prefixed comments, CRLF endings, and optional header rows
// are handled cleanly. Extra tab-separated columns after the gene ID are
// preserved as "; "-joined text so output TSV column counts remain intact, and
// distinct duplicate-ID annotations are merged rather than silently dropped.
func readGeneDescriptions(desc string) (map[string]string, error) {
	descFile, err := os.Open(desc)
	if err != nil {
		return nil, fmt.Errorf("failed to open description file %s: %w", desc, err)
	}
	defer descFile.Close()

	br := bufio.NewReaderSize(descFile, 1<<20)
	geneDesc := make(map[string]string)
	var lineBuf []byte
	lineNum := 0
	sawDataRow := false

	for {
		var rErr error
		lineBuf, rErr = readRawLine(br, lineBuf[:0])
		if len(lineBuf) > 0 || rErr == nil {
			lineNum++
		}
		trimmed := bytes.TrimSpace(lineBuf)
		if len(trimmed) > 0 && trimmed[0] != '#' {
			line := string(lineBuf)
			parts := strings.SplitN(line, "\t", 2)
			if len(parts) < 2 {
				return nil, fmt.Errorf("description file %s invalid format at line %d: expected tab-separated gene_id and description", desc, lineNum)
			}
			geneID := strings.TrimSpace(parts[0])
			rawDesc := parts[1]

			if !sawDataRow && isDescriptionHeaderRow(geneID, rawDesc) {
				sawDataRow = true
				if rErr == io.EOF {
					break
				}
				continue
			}
			sawDataRow = true

			if isValidLookupID(geneID) {
				text := cleanDescription(rawDesc)
				if text != "" && text != "NA" && text != "." {
					if prev, exists := geneDesc[geneID]; !exists {
						geneDesc[geneID] = text
					} else if prev != text && !strings.Contains(prev, text) {
						geneDesc[geneID] = prev + "; " + text
					}
				}
			}
		}

		if rErr != nil {
			if rErr == io.EOF {
				break
			}
			return nil, fmt.Errorf("reading description file %s: %w", desc, rErr)
		}
	}

	if len(geneDesc) == 0 {
		return nil, fmt.Errorf("description file %s contains no valid gene descriptions", desc)
	}
	return geneDesc, nil
}

type enrichSpec struct {
	includePrg  bool
	prgMap      map[string]prgEntry
	includeDesc bool
	descHeader  string
	geneDesc    map[string]string
}

// streamEnrichTsv enriches a split snpEff TSV with optional PRG BLAST columns
// (PercIdent, MATCH_LEN/QLEN, Eval) and/or functional gene descriptions in
// O(unique genes) RAM (never buffering rows in memory) and writes atomically
// via <outPath>.tmp + os.Rename.
func streamEnrichTsv(inPath, outPath string, spec enrichSpec) error {
	inFile, err := os.Open(inPath)
	if err != nil {
		return fmt.Errorf("failed to open %s: %w", inPath, err)
	}
	defer inFile.Close()

	br := bufio.NewReaderSize(inFile, 4<<20)
	var lineBuf []byte
	lineBuf, rErr := readRawLine(br, lineBuf[:0])
	if len(lineBuf) == 0 && rErr != nil {
		if rErr == io.EOF {
			return fmt.Errorf("file %s is empty", inPath)
		}
		return fmt.Errorf("reading %s: %w", inPath, rErr)
	}
	headerLine := string(lineBuf)
	headers := strings.Split(headerLine, "\t")

	geneIdx := -1
	transIdx := -1
	for i, h := range headers {
		switch h {
		case "SNPEFF_GENE_NAME":
			geneIdx = i
		case "SNPEFF_TRANSCRIPT_ID":
			transIdx = i
		}
	}
	if geneIdx == -1 && transIdx == -1 {
		return fmt.Errorf("neither SNPEFF_GENE_NAME nor SNPEFF_TRANSCRIPT_ID found in %s", inPath)
	}

	prgIdx := -1
	descIdx := -1
	var totalRows int64 = -1

	needPass1 := (spec.includePrg && len(spec.prgMap) > 0) || (spec.includeDesc && len(spec.geneDesc) > 0)
	if needPass1 {
		fmt.Println("Comparing gene/transcript names in variant file against sidecar files (streaming) ...")

		seenGene := make(map[string]struct{})
		seenTrans := make(map[string]struct{})
		var (
			prgGeneOverlap  int
			prgTransOverlap int
			descGeneOverlap int
			descTransOverlap int
			sampleGenes     []string
			sampleTrans     []string
			rows            int64
		)

		scanBar := utils.NewBar(-1, "scanning gene/transcript IDs", progressbar.OptionThrottle(65*time.Millisecond))
		for {
			if rErr == io.EOF {
				break
			}
			lineBuf, rErr = readRawLine(br, lineBuf[:0])
			if len(lineBuf) > 0 {
				rows++
				gBytes, tBytes := extractTwoTabFields(lineBuf, geneIdx, transIdx)
				if len(gBytes) > 0 {
					g := string(gBytes)
					if isValidLookupID(g) {
						if _, ok := seenGene[g]; !ok {
							seenGene[g] = struct{}{}
							if len(sampleGenes) < 3 {
								sampleGenes = append(sampleGenes, g)
							}
							if spec.includePrg && spec.prgMap != nil {
								if _, hit := spec.prgMap[g]; hit {
									prgGeneOverlap++
								}
							}
							if spec.includeDesc && spec.geneDesc != nil {
								if _, hit := spec.geneDesc[g]; hit {
									descGeneOverlap++
								}
							}
						}
					}
				}
				if len(tBytes) > 0 {
					t := string(tBytes)
					if isValidLookupID(t) {
						if _, ok := seenTrans[t]; !ok {
							seenTrans[t] = struct{}{}
							if len(sampleTrans) < 3 {
								sampleTrans = append(sampleTrans, t)
							}
							if spec.includePrg && spec.prgMap != nil {
								if _, hit := spec.prgMap[t]; hit {
									prgTransOverlap++
								}
							}
							if spec.includeDesc && spec.geneDesc != nil {
								if _, hit := spec.geneDesc[t]; hit {
									descTransOverlap++
								}
							}
						}
					}
				}
				_ = scanBar.Add(1)
			}
			if rErr != nil {
				if rErr == io.EOF {
					break
				}
				return fmt.Errorf("reading %s: %w", inPath, rErr)
			}
		}
		_ = scanBar.Finish()
		totalRows = rows

		if spec.includePrg && spec.prgMap != nil {
			prgIdx = pickLookupColumn("PRG", geneIdx, transIdx, prgGeneOverlap, prgTransOverlap, sampleGenes, sampleTrans, samplePrgKeys(spec.prgMap, 3))
		}
		if spec.includeDesc && spec.geneDesc != nil {
			descIdx = pickLookupColumn("Description", geneIdx, transIdx, descGeneOverlap, descTransOverlap, sampleGenes, sampleTrans, sampleStringKeys(spec.geneDesc, 3))
		}

		// Rewind input file for Pass 2 streaming write.
		if _, err := inFile.Seek(0, io.SeekStart); err != nil {
			return fmt.Errorf("rewinding %s: %w", inPath, err)
		}
		br.Reset(inFile)
		// Consume the header line we already parsed.
		_, rErr = readRawLine(br, lineBuf[:0])
		if rErr != nil && rErr != io.EOF {
			return fmt.Errorf("re-reading header of %s: %w", inPath, rErr)
		}
	}

	// ----------------------------------------------- Pass 2: stream output ------------------------------------------- //

	tmpOutput := outPath + ".tmp"
	_ = os.Remove(tmpOutput)

	out, err := os.Create(tmpOutput)
	if err != nil {
		return err
	}
	closed := false
	defer func() {
		if !closed {
			out.Close()
			_ = os.Remove(tmpOutput)
		}
	}()

	writer := bufio.NewWriterSize(out, 4<<20)

	var outHeader strings.Builder
	outHeader.WriteString(headerLine)
	if spec.includePrg {
		outHeader.WriteString("\tPercIdent\tMATCH_LEN/QLEN\tEval")
	}
	if spec.includeDesc {
		descCol := spec.descHeader
		if descCol == "" {
			descCol = "Description"
		}
		outHeader.WriteByte('\t')
		outHeader.WriteString(descCol)
	}
	outHeader.WriteByte('\n')

	if _, err := writer.WriteString(outHeader.String()); err != nil {
		return fmt.Errorf("writing header to %s: %w", outPath, err)
	}

	fmt.Printf("\nWriting output to %s\n\n", outPath)

	writeBar := utils.NewBar(totalRows, "writing output", progressbar.OptionThrottle(65*time.Millisecond))
	for {
		if rErr == io.EOF {
			break
		}
		lineBuf, rErr = readRawLine(br, lineBuf[:0])
		if len(lineBuf) > 0 {
			if _, err := writer.Write(lineBuf); err != nil {
				return fmt.Errorf("writing to %s: %w", outPath, err)
			}

			var prgKey, descKey []byte
			if prgIdx >= 0 || descIdx >= 0 {
				prgKey, descKey = extractTwoTabFields(lineBuf, prgIdx, descIdx)
			}

			if spec.includePrg {
				percIdent := "NA"
				matchLenQlen := "NA"
				eval := "NA"
				if prgIdx >= 0 && len(prgKey) > 0 {
					if key := string(prgKey); isValidLookupID(key) {
						if entry, ok := spec.prgMap[key]; ok {
							percIdent = entry.percIdent
							matchLenQlen = entry.matchLenQlen
							eval = entry.eval
						}
					}
				}
				if _, err := writer.WriteString("\t" + percIdent + "\t" + matchLenQlen + "\t" + eval); err != nil {
					return fmt.Errorf("writing to %s: %w", outPath, err)
				}
			}

			if spec.includeDesc {
				description := "NA"
				if descIdx >= 0 && len(descKey) > 0 {
					if key := string(descKey); isValidLookupID(key) {
						if d, ok := spec.geneDesc[key]; ok {
							description = d
						}
					}
				}
				if _, err := writer.WriteString("\t" + description); err != nil {
					return fmt.Errorf("writing to %s: %w", outPath, err)
				}
			}

			if err := writer.WriteByte('\n'); err != nil {
				return fmt.Errorf("writing to %s: %w", outPath, err)
			}
			_ = writeBar.Add(1)
		}
		if rErr != nil {
			if rErr == io.EOF {
				break
			}
			return fmt.Errorf("reading %s: %w", inPath, rErr)
		}
	}
	_ = writeBar.Finish()

	if err := writer.Flush(); err != nil {
		return fmt.Errorf("flushing %s: %w", outPath, err)
	}
	closed = true
	if err := out.Close(); err != nil {
		_ = os.Remove(tmpOutput)
		return fmt.Errorf("closing %s: %w", outPath, err)
	}
	if err := os.Rename(tmpOutput, outPath); err != nil {
		_ = os.Remove(tmpOutput)
		return fmt.Errorf("renaming %s to %s: %w", tmpOutput, outPath, err)
	}
	return nil
}

// pickLookupColumn selects SNPEFF_GENE_NAME or SNPEFF_TRANSCRIPT_ID based on
// whichever has strictly greater overlap with the sidecar keys. When zero IDs
// overlap (e.g. a small/targeted VCF hitting no PRG genes, or a true ID format
// mismatch), it emits a clear diagnostic warning and returns -1 so all rows
// receive "NA" rather than crashing after variant calling and snpEff.
func pickLookupColumn(label string, geneIdx, transIdx, geneOverlap, transOverlap int, sampleGenes, sampleTrans, sampleSidecar []string) int {
	switch {
	case geneOverlap > 0 && geneOverlap >= transOverlap:
		fmt.Printf("%s file matches SNPEFF_GENE_NAME (%d gene matches vs %d transcript matches)\n",
			label, geneOverlap, transOverlap)
		return geneIdx
	case transOverlap > 0:
		fmt.Printf("%s file matches SNPEFF_TRANSCRIPT_ID (%d transcript matches vs %d gene matches)\n",
			label, transOverlap, geneOverlap)
		return transIdx
	default:
		color.Yellow("Warning: 0 %s IDs matched variant SNPEFF_GENE_NAME (%v) or SNPEFF_TRANSCRIPT_ID (%v); sample %s keys: %v — filling %s columns with NA\n",
			label, sampleGenes, sampleTrans, label, sampleSidecar, label)
		return -1
	}
}

func samplePrgKeys(m map[string]prgEntry, n int) []string {
	keys := make([]string, 0, min(len(m), n*4))
	for k := range m {
		keys = append(keys, k)
	}
	sort.Strings(keys)
	if len(keys) > n {
		return keys[:n]
	}
	return keys
}

func sampleStringKeys(m map[string]string, n int) []string {
	keys := make([]string, 0, min(len(m), n*4))
	for k := range m {
		keys = append(keys, k)
	}
	sort.Strings(keys)
	if len(keys) > n {
		return keys[:n]
	}
	return keys
}

// readRawLine reads one arbitrarily long line from br into dst, stripping
// trailing \r and \n.
func readRawLine(br *bufio.Reader, dst []byte) ([]byte, error) {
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

// extractTwoTabFields extracts the idxA-th and idxB-th tab-delimited columns
// from line in a single linear byte scan without allocating. Either index may
// be negative (returning nil for that field), and idxA == idxB is supported.
func extractTwoTabFields(line []byte, idxA, idxB int) (a, b []byte) {
	maxIdx := max(idxA, idxB)
	if maxIdx < 0 {
		return nil, nil
	}
	rest := line
	for col := 0; col <= maxIdx; col++ {
		tab := bytes.IndexByte(rest, '\t')
		var tok []byte
		if tab >= 0 {
			tok = rest[:tab]
			rest = rest[tab+1:]
		} else {
			tok = rest
			rest = nil
		}
		if col == idxA {
			a = tok
		}
		if col == idxB {
			b = tok
		}
		if tab < 0 {
			break
		}
	}
	return a, b
}
