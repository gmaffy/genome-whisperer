// Package genespace ranks the genes in a QTL window as candidates for a trait.
//
// Each gene is scored on independent axes and the tier is derived from them:
//
//	Variant score  (0-4)  the most damaging variant whose genotypes follow the
//	                      resistant/susceptible split (dominant or recessive)
//	Function score (0-3)  PRG hit quality plus description terms from a
//	                      built-in trait profile
//
// Genetic evidence comes first; annotation adjusts the ranking within it.
package genespace

import (
	"bufio"
	"compress/gzip"
	"encoding/csv"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strconv"
	"strings"
	"sync"

	"github.com/fatih/color"
	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/xuri/excelize/v2"
)

// PRG hit thresholds for a hit to count as a real PRG match. Weaker hits still
// earn a function score of 1.
const (
	PrgMinIdentity        = 40.0  // percent identity
	PrgMinCoverage        = 60.0  // alignment length as a percent of query length
	PrgMinSubjectCoverage = 50.0  // alignment length as a percent of subject length
	PrgMinAlignLen        = 150   // minimum aligned residues (aa) to reject short motif/fragment hits
	PrgMaxEvalue          = 1e-10 // e-value
)

// Options configures a GeneSpace run.
type Options struct {
	GFF            string
	VariantTable   string // superVCF table (genome-whisperer or GoBSAseq)
	Chrom          string
	Start, Stop    int
	ResLines       []string
	SusLines       []string
	DescFile       string // optional: id<TAB>description
	PrgFile        string // optional: PRG top-hits table
	OutDir         string
	Trait          string  // built-in profile name
	MinConcordance float64 // 0 < x <= 1
	PromoterLength int     // bp upstream of a gene attributed to it; 0 disables
	// Tester, when set, scores each variant in place of genotype concordance
	// (see VariantTester). Nil keeps genotype concordance.
	Tester VariantTester
	// Reference, when set, supplies the genes, descriptions and PRG hits in
	// place of GFF, DescFile and PrgFile, so many windows share one load
	// (LoadReference).
	Reference *Reference
}

// ─── File helper ─────────────────────────────────────────────────────────────

type gzipReadCloser struct {
	gz *gzip.Reader
	f  *os.File
}

func (g *gzipReadCloser) Read(p []byte) (int, error) { return g.gz.Read(p) }

func (g *gzipReadCloser) Close() error {
	err1 := g.gz.Close()
	err2 := g.f.Close()
	if err1 != nil {
		return err1
	}
	return err2
}

// openMaybeGzip opens a plain or gzip-compressed file (detected by magic bytes).
func openMaybeGzip(path string) (io.ReadCloser, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	var magic [2]byte
	n, err := io.ReadFull(f, magic[:])
	if err != nil && err != io.EOF && err != io.ErrUnexpectedEOF {
		_ = f.Close()
		return nil, err
	}
	if _, err := f.Seek(0, io.SeekStart); err != nil {
		_ = f.Close()
		return nil, err
	}
	if n == 2 && magic[0] == 0x1f && magic[1] == 0x8b {
		gz, err := gzip.NewReader(f)
		if err != nil {
			_ = f.Close()
			return nil, err
		}
		return &gzipReadCloser{gz: gz, f: f}, nil
	}
	return f, nil
}

func appendUnique(dst []string, vals ...string) []string {
	for _, v := range vals {
		v = strings.TrimSpace(v)
		if v != "" && !slices.Contains(dst, v) {
			dst = append(dst, v)
		}
	}
	return dst
}

// ─── Genes ───────────────────────────────────────────────────────────────────

// Gene is one gene in the window, with its isoforms collapsed.
type Gene struct {
	ID          string
	Start, Stop int
	Strand      string
	Transcripts []string
	Aliases     []string // alternate identifiers (e.g. GFF Name, gene_id, locus_tag)
}

func parseAttrs(s string) map[string]string {
	m := make(map[string]string)
	for _, kv := range strings.Split(s, ";") {
		k, v, ok := strings.Cut(strings.TrimSpace(kv), "=")
		if ok && k != "" {
			m[k] = v
		}
	}
	return m
}

// loadGenes reads a plain or gzipped GFF3 and returns the genes on chrom that
// overlap [start, stop], sorted by position. Transcripts (mRNA/transcript rows)
// are grouped by their Parent gene, and gene rows without transcript children
// (e.g. single-exon or non-coding genes) are retained alongside them.
func loadGenes(gff, chrom string, start, stop int) ([]Gene, error) {
	byChrom, err := parseGenes(gff, func(c string) bool { return c == chrom })
	if err != nil {
		return nil, err
	}
	return genesIn(byChrom[chrom], start, stop), nil
}

// genesIn returns the genes of a position-sorted list that overlap
// [start, stop].
func genesIn(genes []Gene, start, stop int) []Gene {
	var out []Gene
	for _, g := range genes {
		if g.Start <= stop && g.Stop >= start {
			out = append(out, g)
		}
	}
	return out
}

// parseGenes reads the genes of a plain or gzipped GFF3 on the chromosomes
// keep accepts, by chromosome, each list sorted by position (see loadGenes).
func parseGenes(gff string, keep func(chrom string) bool) (map[string][]Gene, error) {
	f, err := openMaybeGzip(gff)
	if err != nil {
		return nil, err
	}
	defer f.Close()

	type key struct{ chrom, id string }
	fromTx := make(map[key]*Gene)
	fromGene := make(map[key]*Gene)

	scanner := bufio.NewScanner(f)
	scanner.Buffer(make([]byte, 0, 1024*1024), 10*1024*1024)
	for scanner.Scan() {
		line := strings.TrimRight(scanner.Text(), "\r")
		if strings.HasPrefix(line, "#") || strings.TrimSpace(line) == "" {
			continue
		}
		fields := strings.Split(line, "\t")
		if len(fields) < 9 || !keep(fields[0]) {
			continue
		}
		s, err1 := strconv.Atoi(fields[3])
		e, err2 := strconv.Atoi(fields[4])
		if err1 != nil || err2 != nil {
			continue
		}
		attrs := parseAttrs(fields[8])

		switch fields[2] {
		case "mRNA", "transcript":
			id := attrs["ID"]
			parent, _, _ := strings.Cut(attrs["Parent"], ",")
			if parent == "" {
				parent = id
			}
			if parent == "" {
				continue
			}
			k := key{fields[0], parent}
			g, ok := fromTx[k]
			if !ok {
				g = &Gene{ID: parent, Start: s, Stop: e, Strand: fields[6]}
				fromTx[k] = g
			}
			g.Start = min(g.Start, s)
			g.Stop = max(g.Stop, e)
			if id != "" {
				g.Transcripts = appendUnique(g.Transcripts, id)
			}
			if name := attrs["Name"]; name != "" && name != parent && name != id {
				g.Aliases = appendUnique(g.Aliases, name)
			}
		case "gene":
			if id := attrs["ID"]; id != "" {
				k := key{fields[0], id}
				g, ok := fromGene[k]
				if !ok {
					g = &Gene{ID: id, Start: s, Stop: e, Strand: fields[6]}
					fromGene[k] = g
				} else {
					g.Start = min(g.Start, s)
					g.Stop = max(g.Stop, e)
				}
				for _, attr := range []string{"Name", "gene_id", "locus_tag"} {
					if v := attrs[attr]; v != "" && v != id {
						g.Aliases = appendUnique(g.Aliases, v)
					}
				}
			}
		}
	}
	if err := scanner.Err(); err != nil {
		return nil, err
	}

	merged := make(map[key]*Gene, len(fromTx)+len(fromGene))
	for k, g := range fromTx {
		merged[k] = g
	}
	for k, gg := range fromGene {
		if gt, ok := merged[k]; ok {
			gt.Start = min(gt.Start, gg.Start)
			gt.Stop = max(gt.Stop, gg.Stop)
			gt.Aliases = appendUnique(gt.Aliases, gg.Aliases...)
		} else {
			merged[k] = gg
		}
	}

	byChrom := make(map[string][]Gene)
	for k, g := range merged {
		byChrom[k.chrom] = append(byChrom[k.chrom], *g)
	}
	for _, genes := range byChrom {
		sort.Slice(genes, func(i, j int) bool {
			if genes[i].Start != genes[j].Start {
				return genes[i].Start < genes[j].Start
			}
			return genes[i].ID < genes[j].ID
		})
	}
	return byChrom, nil
}

// ─── Reference ───────────────────────────────────────────────────────────────

// Reference is a genome's genes, gene descriptions and PRG hits, loaded once
// for many GeneSpace windows (Options.Reference).
type Reference struct {
	genes  map[string][]Gene // by chromosome, position-sorted
	descs  map[string]string
	prgs   map[string]PrgHit
	hasDsc bool
	hasPrg bool
}

// LoadReference reads a GFF3 and the optional (empty path) gene description
// and PRG tables.
func LoadReference(gff, descFile, prgFile string) (*Reference, error) {
	if gff == "" {
		return nil, fmt.Errorf("a GFF file is required")
	}
	r := &Reference{hasDsc: descFile != "", hasPrg: prgFile != ""}
	var (
		wg               sync.WaitGroup
		gErr, dErr, pErr error
	)
	wg.Add(3)
	go func() { defer wg.Done(); r.genes, gErr = parseGenes(gff, func(string) bool { return true }) }()
	go func() { defer wg.Done(); r.descs, dErr = geneDescMap(descFile) }()
	go func() { defer wg.Done(); r.prgs, pErr = genePrgMap(prgFile) }()
	wg.Wait()
	switch {
	case gErr != nil:
		return nil, fmt.Errorf("reading GFF file: %w", gErr)
	case dErr != nil:
		return nil, fmt.Errorf("reading gene description file: %w", dErr)
	case pErr != nil:
		return nil, fmt.Errorf("reading PRG file: %w", pErr)
	}
	return r, nil
}

// ─── Descriptions and PRG hits ───────────────────────────────────────────────

func isDescHeaderRow(id, desc string) bool {
	switch strings.ToLower(strings.TrimSpace(id)) {
	case "gene", "gene_id", "geneid", "id", "transcript_id", "transcriptid", "qseqid", "locus":
	default:
		return false
	}
	switch strings.ToLower(strings.TrimSpace(desc)) {
	case "description", "desc", "function", "annotation", "product", "functional_description":
		return true
	default:
		return false
	}
}

func geneDescMap(descFile string) (map[string]string, error) {
	dic := make(map[string]string)
	if descFile == "" {
		return dic, nil
	}
	f, err := openMaybeGzip(descFile)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	scanner := bufio.NewScanner(f)
	scanner.Buffer(make([]byte, 0, 1024*1024), 10*1024*1024)
	firstData := true
	for scanner.Scan() {
		line := strings.TrimRight(scanner.Text(), "\r")
		if firstData {
			line = strings.TrimPrefix(line, "\uFEFF")
		}
		trimmed := strings.TrimSpace(line)
		if trimmed == "" || strings.HasPrefix(trimmed, "#") {
			continue
		}
		fields := strings.Split(line, "\t")
		if len(fields) < 2 {
			continue
		}
		id := strings.TrimSpace(fields[0])
		if id == "" {
			continue
		}
		var parts []string
		for _, col := range fields[1:] {
			if c := strings.TrimSpace(col); c != "" {
				parts = append(parts, c)
			}
		}
		desc := strings.Join(parts, "; ")
		if firstData {
			firstData = false
			if isDescHeaderRow(id, strings.TrimSpace(fields[1])) {
				continue
			}
		}
		if desc == "" {
			continue
		}
		if prev, ok := dic[id]; !ok || prev == "" {
			dic[id] = desc
		} else {
			existing := strings.Split(prev, "; ")
			if !slices.Contains(existing, desc) {
				dic[id] = prev + "; " + desc
			}
		}
	}
	return dic, scanner.Err()
}

// PrgHit is the best PRGdb BLAST hit for one protein.
type PrgHit struct {
	PercIdent       float64
	Coverage        float64 // Length / Qlen, percent
	SubjectCoverage float64 // Length / Slen, percent (0 when Slen absent)
	Length          int
	Qlen            int
	Slen            int
	Eval            float64
	Bitscore        float64
}

// Pass reports whether the hit clears the PRGdb quality thresholds (identity,
// query coverage, E-value, plus alignment length and subject coverage when
// present in the BLAST table so short motif/fragment cross-hits do not pass).
func (h PrgHit) Pass() bool {
	if h.PercIdent < PrgMinIdentity || h.Coverage < PrgMinCoverage || h.Eval > PrgMaxEvalue {
		return false
	}
	if h.Length > 0 && h.Length < PrgMinAlignLen {
		return false
	}
	if (h.Slen > 0 || h.SubjectCoverage > 0) && h.SubjectCoverage < PrgMinSubjectCoverage {
		return false
	}
	return true
}

// betterPrgHit reports whether a is a better BLAST hit than b: a passing hit
// always beats a non-passing fragment hit, then lowest E-value, breaking ties
// (such as Eval == 0) on highest Bitscore, Coverage, SubjectCoverage, and %Identity.
func betterPrgHit(a, b PrgHit) bool {
	if a.Pass() != b.Pass() {
		return a.Pass()
	}
	if a.Eval != b.Eval {
		return a.Eval < b.Eval
	}
	if a.Bitscore != b.Bitscore {
		return a.Bitscore > b.Bitscore
	}
	if a.Coverage != b.Coverage {
		return a.Coverage > b.Coverage
	}
	if a.SubjectCoverage != b.SubjectCoverage {
		return a.SubjectCoverage > b.SubjectCoverage
	}
	return a.PercIdent > b.PercIdent
}

func genePrgMap(prgFile string) (map[string]PrgHit, error) {
	dic := make(map[string]PrgHit)
	if prgFile == "" {
		return dic, nil
	}
	f, err := openMaybeGzip(prgFile)
	if err != nil {
		return nil, err
	}
	defer f.Close()

	r := csv.NewReader(f)
	r.Comma = '\t'
	r.LazyQuotes = true
	r.FieldsPerRecord = -1

	header, err := r.Read()
	if err != nil {
		return nil, fmt.Errorf("reading header: %w", err)
	}
	if len(header) > 0 {
		header[0] = strings.TrimPrefix(header[0], "\uFEFF")
	}
	idx := make(map[string]int, len(header))
	for i, h := range header {
		idx[strings.TrimSpace(h)] = i
	}
	cols := []string{"QseqID", "PercIdent", "Length", "Qlen", "Eval"}
	for _, c := range cols {
		if _, ok := idx[c]; !ok {
			return nil, fmt.Errorf("PRG table missing required columns (%s)", strings.Join(cols, ", "))
		}
	}
	maxIdx := 0
	for _, c := range cols {
		maxIdx = max(maxIdx, idx[c])
	}
	bitIdx, hasBit := idx["Bitscore"]
	slenIdx, hasSlen := idx["Slen"]

	for {
		row, err := r.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, fmt.Errorf("reading row: %w", err)
		}
		if len(row) <= maxIdx {
			continue
		}
		id := strings.TrimSpace(row[idx["QseqID"]])
		if id == "" {
			continue
		}
		pi, _ := strconv.ParseFloat(strings.TrimSpace(row[idx["PercIdent"]]), 64)
		ev, err := strconv.ParseFloat(strings.TrimSpace(row[idx["Eval"]]), 64)
		if err != nil {
			continue
		}
		length, _ := strconv.Atoi(strings.TrimSpace(row[idx["Length"]]))
		qlen, _ := strconv.Atoi(strings.TrimSpace(row[idx["Qlen"]]))
		var slen int
		if hasSlen && slenIdx < len(row) {
			slen, _ = strconv.Atoi(strings.TrimSpace(row[slenIdx]))
		}
		var bit float64
		if hasBit && bitIdx < len(row) {
			bit, _ = strconv.ParseFloat(strings.TrimSpace(row[bitIdx]), 64)
		}
		hit := PrgHit{PercIdent: pi, Length: length, Qlen: qlen, Slen: slen, Eval: ev, Bitscore: bit}
		if qlen > 0 {
			hit.Coverage = 100 * float64(length) / float64(qlen)
		}
		if slen > 0 {
			hit.SubjectCoverage = 100 * float64(length) / float64(slen)
		}
		if old, ok := dic[id]; !ok || betterPrgHit(hit, old) {
			dic[id] = hit
		}
	}
	return dic, nil
}

// ─── Variant table ───────────────────────────────────────────────────────────

// Variant is one row of the superVCF table.
type Variant struct {
	POS          int
	REF          string
	ALT          string
	AnnAllele    string // SNPEFF_ALLELE (when present)
	Effect       string
	Impact       string
	GeneName     string // SNPEFF_GENE_NAME (when present)
	TranscriptID string // SNPEFF_TRANSCRIPT_ID (when present)
	AAChange     string // SNPEFF_AMINO_ACID_CHANGE (when present)
	ResGTs       []string
	SusGTs       []string

	// ResNotSus and SusNotRes are MarkerDesignPipeline's exact splits on
	// one-letter codes: RES_NOT_SUS (resistance dominant) and SUS_NOT_RES
	// (resistance recessive). See codeSplits.
	ResNotSus bool
	SusNotRes bool
	// Row is the full variant table row, for the Variants sheet.
	Row []string

	idx int // position in the table read, for caching tests
}

func cleanAnnField(s string) string {
	s = strings.TrimSpace(s)
	if s == "" || s == "." || strings.EqualFold(s, "NA") {
		return ""
	}
	return s
}

// readVariants reads the variants on chrom within [start, stop] from a superVCF
// table, sorted by position. Sample lists are validated against the header up
// front so only the requested R and S genotypes are retained in memory.
func readVariants(path, chrom string, start, stop int, resLines, susLines []string) ([]Variant, []string, []string, []string, error) {
	f, err := openMaybeGzip(path)
	if err != nil {
		return nil, nil, nil, nil, fmt.Errorf("opening variant table: %w", err)
	}
	defer f.Close()

	r := csv.NewReader(f)
	r.Comma = '\t'
	r.LazyQuotes = true
	r.FieldsPerRecord = -1
	r.ReuseRecord = true

	header, err := r.Read()
	if err != nil {
		return nil, nil, nil, nil, fmt.Errorf("reading header: %w", err)
	}
	header = slices.Clone(header)
	if len(header) > 0 {
		header[0] = strings.TrimPrefix(header[0], "\uFEFF")
	}
	for i, h := range header {
		header[i] = strings.TrimSpace(h)
	}

	col := func(name string) int {
		for i, h := range header {
			if strings.EqualFold(h, name) {
				return i
			}
		}
		return -1
	}
	chromIdx, posIdx := col("CHROM"), col("POS")
	if chromIdx < 0 || posIdx < 0 {
		return nil, nil, nil, nil, fmt.Errorf("variant table missing required columns (CHROM, POS)")
	}
	refIdx, altIdx := col("REF"), col("ALT")
	annAlleleIdx := col("SNPEFF_ALLELE")
	effIdx, impIdx := col("SNPEFF_EFFECT"), col("SNPEFF_IMPACT")
	geneIdx, txIdx := col("SNPEFF_GENE_NAME"), col("SNPEFF_TRANSCRIPT_ID")
	aaIdx := col("SNPEFF_AMINO_ACID_CHANGE")

	var gtCols []string
	gtColIdx := make(map[string]int)
	for i, h := range header {
		if strings.HasSuffix(h, ".GT") {
			gtCols = append(gtCols, h)
			gtColIdx[h] = i
		}
	}
	if len(gtCols) == 0 {
		return nil, nil, nil, nil, fmt.Errorf("variant table has no <sample>.GT columns")
	}

	resCols, susCols, err := validateSampleGroups(resLines, susLines, gtCols)
	if err != nil {
		return nil, nil, nil, nil, err
	}
	resIdx := make([]int, len(resCols))
	for i, c := range resCols {
		resIdx[i] = gtColIdx[c]
	}
	susIdx := make([]int, len(susCols))
	for i, c := range susCols {
		susIdx[i] = gtColIdx[c]
	}

	field := func(row []string, i int) string {
		if i < 0 || i >= len(row) {
			return ""
		}
		return row[i]
	}

	var out []Variant
	for {
		row, err := r.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, nil, nil, nil, fmt.Errorf("reading row: %w", err)
		}
		if field(row, chromIdx) != chrom {
			continue
		}
		pos, err := strconv.Atoi(strings.TrimSpace(field(row, posIdx)))
		if err != nil || pos < start || pos > stop {
			continue
		}
		resGTs := make([]string, len(resIdx))
		for k, idx := range resIdx {
			resGTs[k] = field(row, idx)
		}
		susGTs := make([]string, len(susIdx))
		for k, idx := range susIdx {
			susGTs[k] = field(row, idx)
		}
		ref, alt := strings.TrimSpace(field(row, refIdx)), strings.TrimSpace(field(row, altIdx))
		sc := newSiteCodes(ref, alt)
		resCodes, susCodes := sc.codesOf(resGTs), sc.codesOf(susGTs)
		out = append(out, Variant{
			POS:          pos,
			REF:          ref,
			ALT:          alt,
			AnnAllele:    cleanAnnField(field(row, annAlleleIdx)),
			Effect:       cleanAnnField(field(row, effIdx)),
			Impact:       cleanAnnField(field(row, impIdx)),
			GeneName:     cleanAnnField(field(row, geneIdx)),
			TranscriptID: cleanAnnField(field(row, txIdx)),
			AAChange:     cleanAnnField(field(row, aaIdx)),
			ResGTs:       resGTs,
			SusGTs:       susGTs,
			ResNotSus:    codeSplits(susCodes, resCodes),
			SusNotRes:    codeSplits(resCodes, susCodes),
			Row:          slices.Clone(row),
			idx:          len(out),
		})
	}
	sort.SliceStable(out, func(i, j int) bool { return out[i].POS < out[j].POS })
	return out, header, resCols, susCols, nil
}

// sampleGTCols maps line names (e.g. "R1", or "R1.GT") to their genotype
// column headers ("R1.GT"). Names are trimmed and blanks skipped; missing or
// duplicate lines are errors so typos or accidental double-weighting fail fast.
func sampleGTCols(lines, gtCols []string) ([]string, error) {
	var cols, missing, dups []string
	seen := make(map[string]bool)
	for _, l := range lines {
		l = strings.TrimSpace(l)
		if l == "" {
			continue
		}
		col := strings.TrimSuffix(l, ".GT") + ".GT"
		if !slices.Contains(gtCols, col) {
			missing = append(missing, l)
			continue
		}
		if seen[col] {
			dups = append(dups, strings.TrimSuffix(col, ".GT"))
			continue
		}
		seen[col] = true
		cols = append(cols, col)
	}
	if len(missing) > 0 {
		return nil, fmt.Errorf("no genotype column for %s (available: %s)",
			strings.Join(missing, ", "), strings.Join(gtCols, ", "))
	}
	if len(dups) > 0 {
		return nil, fmt.Errorf("duplicate line(s): %s", strings.Join(dups, ", "))
	}
	if len(cols) == 0 {
		return nil, fmt.Errorf("no line names given")
	}
	return cols, nil
}

func validateSampleGroups(resLines, susLines, gtCols []string) ([]string, []string, error) {
	resCols, err := sampleGTCols(resLines, gtCols)
	if err != nil {
		return nil, nil, fmt.Errorf("--res-lines: %w", err)
	}
	susCols, err := sampleGTCols(susLines, gtCols)
	if err != nil {
		return nil, nil, fmt.Errorf("--sus-lines: %w", err)
	}
	var overlap []string
	for _, c := range susCols {
		if slices.Contains(resCols, c) {
			overlap = append(overlap, strings.TrimSuffix(c, ".GT"))
		}
	}
	if len(overlap) > 0 {
		return nil, nil, fmt.Errorf("line(s) cannot appear in both --res-lines and --sus-lines: %s",
			strings.Join(overlap, ", "))
	}
	return resCols, susCols, nil
}

// ─── Genotype concordance ────────────────────────────────────────────────────

// normGT parses a diploid genotype into sorted alleles. Phasing is dropped,
// "1/0" becomes "0/1", a haploid call "1" becomes "1/1", and any missing
// allele makes the whole call missing (ok == false).
func normGT(gt string) (a, b string, ok bool) {
	gt = strings.ReplaceAll(strings.TrimSpace(gt), "|", "/")
	parts := strings.Split(gt, "/")
	switch len(parts) {
	case 1:
		a, b = parts[0], parts[0]
	case 2:
		a, b = parts[0], parts[1]
	default:
		return "", "", false
	}
	if a == "" || a == "." || b == "" || b == "." {
		return "", "", false
	}
	if a > b {
		a, b = b, a
	}
	return a, b, true
}

// SNPTest is the result of testing one variant against the R/S split.
type SNPTest struct {
	Concordance float64 // 0-1, balanced between the R and S groups
	Mode        string  // "DOM", "REC", "DOM/REC" or "" when untestable
	Allele      string  // the allele that marks the resistant group
	// SusAllele is the allele that marks the susceptible group, when a
	// VariantTester knows it. Genotype concordance leaves it empty.
	SusAllele string
	Testable  bool
}

// VariantTester scores one variant against the R/S split in place of
// genotype concordance: for example a read-count test for pooled bulks, whose
// diploid genotype calls are 0/1 at any allele frequency and so cannot show a
// split. chrom is the window's chromosome and v the variant as read from the
// table, R/S genotypes included.
//
// Concordance must lie in [0, 1]: it is compared with MinConcordance and
// reported like genotype concordance. Allele and SusAllele may be allele
// indices ("0" = REF, "1" = first ALT, ...) or allele bases. On a
// multiallelic row the annotated effect counts only when SNPEFF_ALLELE is
// Allele or SusAllele. Return Testable = false for a variant the tester
// cannot score.
type VariantTester func(chrom string, v Variant) SNPTest

// testSNP tests a variant under both inheritance modes, for every allele seen
// (the reference allele included, since the reference genome may itself be
// resistant):
//
//	DOM: resistant lines carry the allele, susceptible lines don't.
//	REC: resistant lines are homozygous for it, susceptible lines aren't.
//
// Concordance is the mean of the R and S match fractions, so a large group
// can't hide a mismatch in a small one. Missing calls are ignored, but the
// variant is untestable unless both groups have a call and at least half of
// all lines are called.
func testSNP(resGTs, susGTs []string) SNPTest {
	type call struct{ a, b string }
	parse := func(gts []string) []call {
		var out []call
		for _, g := range gts {
			if a, b, ok := normGT(g); ok {
				out = append(out, call{a, b})
			}
		}
		return out
	}
	rc, sc := parse(resGTs), parse(susGTs)
	if len(rc) == 0 || len(sc) == 0 || 2*(len(rc)+len(sc)) < len(resGTs)+len(susGTs) {
		return SNPTest{}
	}

	alleleSet := make(map[string]struct{})
	for _, c := range append(slices.Clone(rc), sc...) {
		alleleSet[c.a] = struct{}{}
		alleleSet[c.b] = struct{}{}
	}
	alleles := make([]string, 0, len(alleleSet))
	for a := range alleleSet {
		alleles = append(alleles, a)
	}
	sort.Strings(alleles)

	frac := func(calls []call, pred func(call) bool) float64 {
		n := 0
		for _, c := range calls {
			if pred(c) {
				n++
			}
		}
		return float64(n) / float64(len(calls))
	}

	best := SNPTest{Testable: true}
	const eps = 1e-9
	for _, al := range alleles {
		carries := func(c call) bool { return c.a == al || c.b == al }
		hom := func(c call) bool { return c.a == al && c.b == al }

		dom := (frac(rc, carries) + frac(sc, func(c call) bool { return !carries(c) })) / 2
		rec := (frac(rc, hom) + frac(sc, func(c call) bool { return !hom(c) })) / 2

		score, mode := dom, "DOM"
		switch {
		case math.Abs(dom-rec) < eps:
			mode = "DOM/REC"
		case rec > dom:
			score, mode = rec, "REC"
		}
		if score > best.Concordance+eps {
			best.Concordance, best.Mode, best.Allele = score, mode, al
		}
	}
	return best
}

// ─── Scoring ─────────────────────────────────────────────────────────────────

var (
	highEffects = []string{
		// Legacy GATK-mode EFF terms
		"STOP_GAINED", "STOP_LOST", "START_LOST", "FRAME_SHIFT",
		"SPLICE_SITE_ACCEPTOR", "SPLICE_SITE_DONOR", "EXON_DELETED", "RARE_AMINO_ACID",
		// Standard VCF INFO/ANN Sequence Ontology terms (uppercased)
		"FRAMESHIFT_VARIANT", "SPLICE_ACCEPTOR_VARIANT", "SPLICE_DONOR_VARIANT",
		"EXON_LOSS_VARIANT", "RARE_AMINO_ACID_VARIANT", "TRANSCRIPT_ABLATION",
		"GENE_FUSION", "BIDIRECTIONAL_GENE_FUSION", "CHROMOSOME_NUMBER_VARIATION",
		"FEATURE_ABLATION",
	}
	moderateEffects = []string{
		// Legacy GATK-mode EFF terms
		"NON_SYNONYMOUS_CODING", "NON_SYNONYMOUS_START", "CODON_CHANGE",
		"CODON_INSERTION", "CODON_DELETION",
		"CODON_CHANGE_PLUS_CODON_INSERTION", "CODON_CHANGE_PLUS_CODON_DELETION",
		"UTR_5_DELETED", "UTR_3_DELETED", "SPLICE_SITE_BRANCH_U12",
		// Standard VCF INFO/ANN Sequence Ontology terms (uppercased)
		"MISSENSE_VARIANT", "INFRAME_INSERTION", "INFRAME_DELETION",
		"DISRUPTIVE_INFRAME_INSERTION", "DISRUPTIVE_INFRAME_DELETION",
		"CONSERVATIVE_INFRAME_INSERTION", "CONSERVATIVE_INFRAME_DELETION",
		"5_PRIME_UTR_TRUNCATION", "3_PRIME_UTR_TRUNCATION", "PROTEIN_ALTERING_VARIANT",
	}
	regulatoryEffects = []string{
		// Legacy GATK-mode EFF terms
		"UTR_5_PRIME", "UTR_3_PRIME", "SPLICE_SITE_REGION", "START_GAINED", "NON_SYNONYMOUS_STOP",
		// Standard VCF INFO/ANN Sequence Ontology terms (uppercased)
		"5_PRIME_UTR_VARIANT", "3_PRIME_UTR_VARIANT", "SPLICE_REGION_VARIANT",
		"5_PRIME_UTR_PREMATURE_START_CODON_GAIN_VARIANT", "INITIATOR_CODON_VARIANT",
		"SPLICE_DONOR_5TH_BASE_VARIANT", "SPLICE_DONOR_REGION_VARIANT",
		"SPLICE_POLYPYRIMIDINE_TRACT_VARIANT",
	}
	silentEffects = []string{
		// Legacy GATK-mode EFF terms
		"SYNONYMOUS_CODING", "SYNONYMOUS_STOP", "SYNONYMOUS_START",
		// Standard VCF INFO/ANN Sequence Ontology terms (uppercased)
		"SYNONYMOUS_VARIANT", "STOP_RETAINED_VARIANT", "START_RETAINED_VARIANT",
	}
	upstreamEffects = []string{"UPSTREAM", "UPSTREAM_GENE_VARIANT"}
)

// nonSigEffects are the effects that do not make a variant a "Sig SNP".
var nonSigEffects = []string{
	"UPSTREAM", "UPSTREAM_GENE_VARIANT", "DOWNSTREAM", "DOWNSTREAM_GENE_VARIANT",
	"INTRON", "INTRON_VARIANT", "INTERGENIC", "INTERGENIC_REGION",
}

// isSigEffect reports whether a variant's effect is anything other than
// upstream, downstream, synonymous, intronic or intergenic. An empty effect is
// not significant.
func isSigEffect(effect string) bool {
	for _, p := range splitEffectTerms(effect) {
		if !slices.Contains(nonSigEffects, p) && !slices.Contains(silentEffects, p) {
			return true
		}
	}
	return false
}

func splitEffectTerms(effect string) []string {
	raw := strings.FieldsFunc(strings.ToUpper(strings.TrimSpace(effect)), func(r rune) bool {
		return r == '&' || r == '+'
	})
	out := raw[:0]
	for _, p := range raw {
		if p = strings.TrimSpace(p); p != "" {
			out = append(out, p)
		}
	}
	return out
}

// impactScore scores one concordant variant:
//
//	4 HIGH · 3 MODERATE · 2 UTR / splice region / other LOW · 1 upstream · 0 other
//
// Purely synonymous changes score 0 even though snpEff calls them LOW (compound
// annotations such as synonymous_variant&splice_region_variant retain their
// non-silent component's score). A variant that only reaches the gene through
// its promoter window scores at most 1. Both legacy EFF and standard ANN
// Sequence Ontology effect names are supported.
func impactScore(impact, effect string, upstream bool) int {
	if upstream {
		return 1
	}
	parts := splitEffectTerms(effect)
	if len(parts) > 0 {
		allSilent := true
		for _, p := range parts {
			if !slices.Contains(silentEffects, p) {
				allSilent = false
				break
			}
		}
		if allSilent {
			return 0
		}
	}
	switch strings.ToUpper(strings.TrimSpace(impact)) {
	case "HIGH":
		return 4
	case "MODERATE":
		return 3
	case "LOW":
		return 2
	}
	best := 0
	for _, p := range parts {
		switch {
		case slices.Contains(highEffects, p):
			best = max(best, 4)
		case slices.Contains(moderateEffects, p):
			best = max(best, 3)
		case slices.Contains(regulatoryEffects, p):
			best = max(best, 2)
		case slices.Contains(upstreamEffects, p):
			best = max(best, 1)
		}
	}
	return best
}

// Tier is a candidate class, A (best) to D.
type Tier struct {
	Rank  int // 1 = A … 4 = D, for sorting
	Code  string
	Label string
	Hex   string // row fill colour
}

var (
	TierA = Tier{1, "A", "Lead candidate", "FF9900"}
	TierB = Tier{2, "B", "Strong", "FFD966"}
	TierC = Tier{3, "C", "Plausible", "9DC3E6"}
	TierD = Tier{4, "D", "Positional only", "FFFFFF"}
)

// ClassifyTier combines the scores:
//
//	A  variant >= 3 and function >= 2
//	B  variant >= 2, or (any concordant variant and function >= 2)
//	C  function >= 2
//	D  everything else
func ClassifyTier(variantScore, functionScore, numConcordant int) Tier {
	switch {
	case variantScore >= 3 && functionScore >= 2:
		return TierA
	case variantScore >= 2 || (numConcordant > 0 && functionScore >= 2):
		return TierB
	case functionScore >= 2:
		return TierC
	default:
		return TierD
	}
}

// functionScore scores how plausible a gene is for the trait:
//
//	3 PRG pass and strong term · 2 PRG pass or strong term
//	1 weak term, weak PRG hit or TF · 0 nothing
func functionScore(prg *PrgHit, strong, weak, tf []string) int {
	prgPass := prg != nil && prg.Pass()
	switch {
	case prgPass && len(strong) > 0:
		return 3
	case prgPass || len(strong) > 0:
		return 2
	case prg != nil || len(weak) > 0 || len(tf) > 0:
		return 1
	}
	return 0
}

// GeneSpaceRow is one gene in the output.
type GeneSpaceRow struct {
	Gene        string
	Chrom       string
	Start, Stop int
	Strand      string

	NumVariants     int     // gene body + promoter window
	NumSig          int     // of those, effect not upstream/downstream/synonymous/intronic/intergenic
	NumResNotSus    int     // of those, RES_NOT_SUS split (resistance dominant)
	NumSusNotRes    int     // of those, SUS_NOT_RES split (resistance recessive)
	VariantsPerKb   float64 // gene body only
	NumConcordant   int
	BestConcordance float64 // concordance of the top concordant variant (or best testable when none qualify)
	BestMode        string  // mode of the top concordant variant
	TopPos          int     // genomic POS of the top concordant variant (0 when none)
	TopAllele       string  // allele marking the resistant group at the top concordant variant
	TopEffect       string  // effect of the top concordant variant
	TopAAChange     string  // amino-acid change of the top concordant variant (when on this gene/allele)
	VariantScore    int

	PRG           *PrgHit // nil when no hit
	Description   string
	MatchedTerms  []string
	IsTF          bool
	FunctionScore int

	Tier Tier
}

func stripGFFPrefix(id string) string {
	for _, p := range []string{"gene:", "transcript:", "mRNA:", "mrna:", "CDS:", "cds:"} {
		if strings.HasPrefix(id, p) {
			return id[len(p):]
		}
	}
	return id
}

// matchesGene reports whether a variant's snpEff gene/transcript annotation
// refers to g. When the variant table has no gene/transcript annotation for
// this row, it returns true to fall back to coordinate-based attribution.
func matchesGene(g Gene, geneName, txID string) bool {
	if geneName == "" && txID == "" {
		return true
	}
	match := func(target string) bool {
		if target == "" {
			return false
		}
		norm := stripGFFPrefix(target)
		check := func(cand string) bool {
			return cand == target || stripGFFPrefix(cand) == norm
		}
		if check(g.ID) {
			return true
		}
		for _, tx := range g.Transcripts {
			if check(tx) {
				return true
			}
		}
		for _, al := range g.Aliases {
			if check(al) {
				return true
			}
		}
		return false
	}
	return match(geneName) || match(txID)
}

func resolveAlleleToken(tok, ref string, alts []string) string {
	if idx, err := strconv.Atoi(tok); err == nil && idx >= 0 {
		if idx == 0 && ref != "" {
			return ref
		}
		if idx >= 1 && idx <= len(alts) {
			return alts[idx-1]
		}
	}
	return tok
}

// alleleSplitsRS checks on a multiallelic site whether the annotated allele
// (SNPEFF_ALLELE) itself differentiates R and S (as either the resistant or
// susceptible allele) at concordance >= minConc. Biallelic sites or rows
// without SNPEFF_ALLELE always return true.
func alleleSplitsRS(resGTs, susGTs []string, ref, alt, annAllele string, minConc float64) bool {
	if annAllele == "" || !strings.Contains(alt, ",") {
		return true
	}
	alts := strings.Split(alt, ",")
	for i := range alts {
		alts[i] = strings.TrimSpace(alts[i])
	}
	type call struct{ a, b string }
	parse := func(gts []string) []call {
		var out []call
		for _, g := range gts {
			if a, b, ok := normGT(g); ok {
				out = append(out, call{
					a: resolveAlleleToken(a, ref, alts),
					b: resolveAlleleToken(b, ref, alts),
				})
			}
		}
		return out
	}
	rc, sc := parse(resGTs), parse(susGTs)
	if len(rc) == 0 || len(sc) == 0 {
		return false
	}
	frac := func(calls []call, pred func(call) bool) float64 {
		n := 0
		for _, c := range calls {
			if pred(c) {
				n++
			}
		}
		return float64(n) / float64(len(calls))
	}
	carries := func(c call) bool { return c.a == annAllele || c.b == annAllele }
	hom := func(c call) bool { return c.a == annAllele && c.b == annAllele }

	rDom := (frac(rc, carries) + frac(sc, func(c call) bool { return !carries(c) })) / 2
	rRec := (frac(rc, hom) + frac(sc, func(c call) bool { return !hom(c) })) / 2
	sDom := (frac(sc, carries) + frac(rc, func(c call) bool { return !carries(c) })) / 2
	sRec := (frac(sc, hom) + frac(rc, func(c call) bool { return !hom(c) })) / 2
	best := max(max(rDom, rRec), max(sDom, sRec))
	return best+1e-9 >= minConc
}

// testedAlleleAnnotated is alleleSplitsRS for a VariantTester: on a
// multiallelic row the annotated allele (SNPEFF_ALLELE) must be the allele the
// tester says marks R or S. Biallelic rows or rows without SNPEFF_ALLELE always
// return true.
func testedAlleleAnnotated(v Variant, t SNPTest) bool {
	if v.AnnAllele == "" || !strings.Contains(v.ALT, ",") {
		return true
	}
	alts := strings.Split(v.ALT, ",")
	for i := range alts {
		alts[i] = strings.TrimSpace(alts[i])
	}
	for _, a := range []string{t.Allele, t.SusAllele} {
		if a != "" && resolveAlleleToken(a, v.REF, alts) == v.AnnAllele {
			return true
		}
	}
	return false
}

// scoreGene attributes variants to g and scores it. variants must be sorted.
//
// test scores each variant; nil means genotype concordance (testSNP).
func scoreGene(g Gene, variants []Variant, minConc float64, promoter int,
	desc string, prg *PrgHit, prof Profile, test func(Variant) SNPTest) GeneSpaceRow {

	lo, hi := g.Start, g.Stop
	switch g.Strand {
	case "+":
		lo -= promoter
	case "-":
		hi += promoter
	}
	i := sort.Search(len(variants), func(i int) bool { return variants[i].POS >= lo })
	j := sort.Search(len(variants), func(i int) bool { return variants[i].POS > hi })

	row := GeneSpaceRow{Gene: g.ID, Start: g.Start, Stop: g.Stop, Strand: g.Strand,
		Description: desc, PRG: prg}

	bodyVariants := 0
	maxTestableConc := 0.0
	bestConc := -1.0
	for _, v := range variants[i:j] {
		row.NumVariants++
		if isSigEffect(v.Effect) {
			row.NumSig++
		}
		if v.ResNotSus {
			row.NumResNotSus++
		}
		if v.SusNotRes {
			row.NumSusNotRes++
		}
		upstream := v.POS < g.Start || v.POS > g.Stop
		if !upstream {
			bodyVariants++
		}
		var t SNPTest
		if test != nil {
			t = test(v)
		} else {
			t = testSNP(v.ResGTs, v.SusGTs)
		}
		if !t.Testable || math.IsNaN(t.Concordance) {
			continue
		}
		maxTestableConc = max(maxTestableConc, t.Concordance)
		if t.Concordance+1e-9 < minConc {
			continue
		}
		row.NumConcordant++

		var s int
		var effLabel, aaChange string
		switch {
		case upstream:
			s = impactScore(v.Impact, v.Effect, true)
			effLabel = "UPSTREAM (promoter window)"
		case !matchesGene(g, v.GeneName, v.TranscriptID):
			// Do not credit an overlapping gene's coding impact to g.
			s = 0
			target := v.GeneName
			if target == "" {
				target = v.TranscriptID
			}
			if v.Effect != "" {
				effLabel = fmt.Sprintf("other_gene (%s: %s)", target, v.Effect)
			} else {
				effLabel = fmt.Sprintf("other_gene (%s)", target)
			}
		case test == nil && !alleleSplitsRS(v.ResGTs, v.SusGTs, v.REF, v.ALT, v.AnnAllele, minConc),
			test != nil && !testedAlleleAnnotated(v, t):
			// Multiallelic site where the annotated allele is not driving the R/S split.
			s = 0
			if v.Effect != "" {
				effLabel = fmt.Sprintf("other_allele (%s: %s)", v.AnnAllele, v.Effect)
			} else {
				effLabel = fmt.Sprintf("other_allele (%s)", v.AnnAllele)
			}
		default:
			s = impactScore(v.Impact, v.Effect, false)
			effLabel = v.Effect
			aaChange = v.AAChange
		}

		resAllele := t.Allele
		if v.REF != "" || v.ALT != "" {
			var alts []string
			if v.ALT != "" {
				alts = strings.Split(v.ALT, ",")
				for k := range alts {
					alts[k] = strings.TrimSpace(alts[k])
				}
			}
			resAllele = resolveAlleleToken(t.Allele, v.REF, alts)
		}

		if s > row.VariantScore || (s == row.VariantScore && t.Concordance > bestConc+1e-9) || row.NumConcordant == 1 {
			row.VariantScore = s
			bestConc = t.Concordance
			row.BestMode = t.Mode
			row.TopPos = v.POS
			row.TopAllele = resAllele
			row.TopEffect = effLabel
			row.TopAAChange = aaChange
		}
	}
	if row.NumConcordant > 0 {
		row.BestConcordance = bestConc
	} else {
		row.BestConcordance = maxTestableConc
	}
	if kb := float64(g.Stop-g.Start+1) / 1000; kb > 0 {
		row.VariantsPerKb = math.Round(float64(bodyVariants)/kb*100) / 100
	}

	strong := matchTerms(prof.Strong, desc)
	weak := matchTerms(prof.Weak, desc)
	tf := matchTerms(prof.TF, desc)
	row.MatchedTerms = append(append(append([]string{}, strong...), weak...), tf...)
	row.IsTF = len(tf) > 0
	row.FunctionScore = functionScore(prg, strong, weak, tf)
	row.Tier = ClassifyTier(row.VariantScore, row.FunctionScore, row.NumConcordant)
	return row
}

// SortRows orders rows best-first: tier, variant score, function score, best
// concordance, number of concordant variants, then position.
func SortRows(rows []GeneSpaceRow) {
	sort.SliceStable(rows, func(i, j int) bool {
		a, b := rows[i], rows[j]
		switch {
		case a.Tier.Rank != b.Tier.Rank:
			return a.Tier.Rank < b.Tier.Rank
		case a.VariantScore != b.VariantScore:
			return a.VariantScore > b.VariantScore
		case a.FunctionScore != b.FunctionScore:
			return a.FunctionScore > b.FunctionScore
		case a.BestConcordance != b.BestConcordance:
			return a.BestConcordance > b.BestConcordance
		case a.NumConcordant != b.NumConcordant:
			return a.NumConcordant > b.NumConcordant
		case a.Start != b.Start:
			return a.Start < b.Start
		}
		return a.Gene < b.Gene
	})
}

// ─── Run ─────────────────────────────────────────────────────────────────────

func (o *Options) validate() error {
	switch {
	case (o.GFF == "" && o.Reference == nil) || o.VariantTable == "" || o.Chrom == "":
		return fmt.Errorf("--gff, --variant and --chrom are required")
	case o.Start < 0 || o.Stop < o.Start:
		return fmt.Errorf("invalid window %d-%d", o.Start, o.Stop)
	case o.MinConcordance <= 0 || o.MinConcordance > 1:
		return fmt.Errorf("--min-concordance must be in (0, 1], got %g", o.MinConcordance)
	case o.PromoterLength < 0:
		return fmt.Errorf("--promoter-length must be >= 0, got %d", o.PromoterLength)
	}
	if o.OutDir == "" {
		o.OutDir = "."
	}
	if o.Trait == "" {
		o.Trait = DefaultProfile
	}
	return nil
}

// GeneSpace scores every gene in the window and writes the Excel report. It
// returns the rows (best first) and the path written.
func GeneSpace(opts Options) ([]GeneSpaceRow, string, error) {
	if err := opts.validate(); err != nil {
		return nil, "", err
	}
	prof, err := GetProfile(opts.Trait)
	if err != nil {
		return nil, "", err
	}
	if err := os.MkdirAll(opts.OutDir, 0755); err != nil {
		return nil, "", fmt.Errorf("creating output directory %s: %w", opts.OutDir, err)
	}
	ref := opts.Reference
	if (ref == nil && opts.DescFile == "") || (ref != nil && !ref.hasDsc) {
		color.Yellow("⚠ No --gene-description-tsv given: description terms will not be scored")
	}
	if (ref == nil && opts.PrgFile == "") || (ref != nil && !ref.hasPrg) {
		color.Yellow("⚠ No --prg given: PRG hits will not be scored")
	}

	color.Green("▶ GeneSpace %s:%d-%d (trait profile: %s)", opts.Chrom, opts.Start, opts.Stop, prof.Name)

	// Load the reference files while the variant table loads.
	var (
		wg               sync.WaitGroup
		genes            []Gene
		descs            map[string]string
		prgs             map[string]PrgHit
		gErr, dErr, pErr error
	)
	if ref != nil {
		genes, descs, prgs = genesIn(ref.genes[opts.Chrom], opts.Start, opts.Stop), ref.descs, ref.prgs
	} else {
		wg.Add(3)
		go func() { defer wg.Done(); genes, gErr = loadGenes(opts.GFF, opts.Chrom, opts.Start, opts.Stop) }()
		go func() { defer wg.Done(); descs, dErr = geneDescMap(opts.DescFile) }()
		go func() { defer wg.Done(); prgs, pErr = genePrgMap(opts.PrgFile) }()
	}

	// Read past the window edges so promoter windows of edge genes are complete.
	variants, header, resCols, susCols, vErr := readVariants(opts.VariantTable, opts.Chrom,
		max(0, opts.Start-opts.PromoterLength), opts.Stop+opts.PromoterLength,
		opts.ResLines, opts.SusLines)
	wg.Wait()

	switch {
	case vErr != nil:
		return nil, "", fmt.Errorf("reading variant table: %w", vErr)
	case gErr != nil:
		return nil, "", fmt.Errorf("reading GFF file: %w", gErr)
	case dErr != nil:
		return nil, "", fmt.Errorf("reading gene description file: %w", dErr)
	case pErr != nil:
		return nil, "", fmt.Errorf("reading PRG file: %w", pErr)
	}

	if len(genes) == 0 {
		return nil, "", fmt.Errorf("no genes found on %s between %d and %d", opts.Chrom, opts.Start, opts.Stop)
	}

	// A Tester runs once per variant: its result is shared by every gene the
	// variant counts toward and by the Variants sheet.
	var test func(Variant) SNPTest
	if opts.Tester != nil {
		cache := make(map[int]SNPTest, len(variants))
		test = func(v Variant) SNPTest {
			if t, ok := cache[v.idx]; ok {
				return t
			}
			t := opts.Tester(opts.Chrom, v)
			cache[v.idx] = t
			return t
		}
	}
	// PRG hit and description per gene, transcript and alias ID, for the
	// Variants sheet when the table has no such columns.
	idPrg := map[string]*PrgHit{}
	idDesc := map[string]string{}

	bar := utils.NewBar(int64(len(genes)), "Scoring genes")
	release := utils.AttachBar(bar)
	rows := make([]GeneSpaceRow, 0, len(genes))
	for _, g := range genes {
		ids := make([]string, 0, 1+len(g.Transcripts)+len(g.Aliases))
		ids = append(ids, g.ID)
		ids = append(ids, g.Transcripts...)
		ids = append(ids, g.Aliases...)
		desc := ""
		for _, id := range ids {
			if d, ok := descs[id]; ok && d != "" {
				desc = d
				break
			}
		}
		var prg *PrgHit
		for _, id := range ids {
			if h, ok := prgs[id]; ok && (prg == nil || betterPrgHit(h, *prg)) {
				h := h
				prg = &h
			}
		}
		for _, id := range ids {
			if prg != nil {
				idPrg[id] = prg
			}
			if desc != "" {
				idDesc[id] = desc
			}
		}
		row := scoreGene(g, variants, opts.MinConcordance, opts.PromoterLength, desc, prg, prof, test)
		row.Chrom = opts.Chrom
		rows = append(rows, row)
		_ = bar.Add(1)
	}
	_ = bar.Finish()
	release()
	fmt.Fprintln(os.Stderr)

	SortRows(rows)

	counts := map[string]int{}
	for _, r := range rows {
		counts[r.Tier.Code]++
	}
	color.Cyan("✔ Scored %d genes, %d variants: A=%d B=%d C=%d D=%d",
		len(rows), len(variants), counts["A"], counts["B"], counts["C"], counts["D"])

	stem := filepath.Join(opts.OutDir, fmt.Sprintf("GeneSpace_%s_%d-%d", opts.Chrom, opts.Start, opts.Stop))
	excelPath := stem + ".xlsx"
	// The Variants sheet lists the window itself, not the promoter margin.
	lo := sort.Search(len(variants), func(i int) bool { return variants[i].POS >= opts.Start })
	hi := sort.Search(len(variants), func(i int) bool { return variants[i].POS > opts.Stop })
	inWindow := variants[lo:hi]
	candidate := make([]bool, len(inWindow))
	for i, v := range inWindow {
		var t SNPTest
		if test != nil {
			t = test(v)
		} else {
			t = testSNP(v.ResGTs, v.SusGTs)
		}
		candidate[i] = t.Testable && !math.IsNaN(t.Concordance) && t.Concordance+1e-9 >= opts.MinConcordance
	}
	sheet := variantSheetInput{
		header: header, resCols: resCols, susCols: susCols,
		variants: inWindow, candidate: candidate,
		annotation: func(v Variant) (*PrgHit, string) {
			var prg *PrgHit
			desc := ""
			for _, id := range []string{v.GeneName, v.TranscriptID, stripGFFPrefix(v.GeneName), stripGFFPrefix(v.TranscriptID)} {
				if id == "" {
					continue
				}
				if prg == nil {
					prg = idPrg[id]
				}
				if desc == "" {
					desc = idDesc[id]
				}
			}
			return prg, desc
		},
	}
	if err := WriteGeneSpaceExcel(rows, prof, excelPath, sheet); err != nil {
		return nil, "", fmt.Errorf("writing Excel file: %w", err)
	}
	tsvPath := stem + ".tsv"
	if err := WriteGeneSpaceTSV(rows, tsvPath); err != nil {
		return nil, "", fmt.Errorf("writing TSV file: %w", err)
	}
	return rows, excelPath, nil
}

// ─── Excel & TSV export ──────────────────────────────────────────────────────

var excelHeaders = []string{
	"Gene", "Chrom", "Start", "Stop",
	"PRG %Identity", "PRG Match/Qlen", "PRG E-value",
	"Gene description",
	"# Variants", "# Sig SNPs", "# ResNotSus (DOM)", "# SusNotRes (REC)",
	"Tier",
}

func (r GeneSpaceRow) cells() []any {
	var pi, ml, ev any = "", "", ""
	if r.PRG != nil {
		pi = r.PRG.PercIdent
		ml = fmt.Sprintf("%d/%d", r.PRG.Length, r.PRG.Qlen)
		ev = r.PRG.Eval
	}
	return []any{
		r.Gene, r.Chrom, r.Start, r.Stop,
		pi, ml, ev,
		r.Description,
		r.NumVariants, r.NumSig, r.NumResNotSus, r.NumSusNotRes,
		r.Tier.Code,
	}
}

// WriteGeneSpaceTSV writes the sorted GeneSpace summary table to a TSV file
// atomically (matching the columns of the GeneSpace Excel sheet).
func WriteGeneSpaceTSV(rows []GeneSpaceRow, outPath string) error {
	tmpPath := outPath + ".tmp"
	f, err := os.Create(tmpPath)
	if err != nil {
		return fmt.Errorf("creating TSV file: %w", err)
	}
	w := bufio.NewWriterSize(f, 256*1024)
	writeRow := func(vals []string) error {
		for i, v := range vals {
			if i > 0 {
				if err := w.WriteByte('\t'); err != nil {
					return err
				}
			}
			v = strings.NewReplacer("\t", " ", "\r", " ", "\n", " ").Replace(v)
			if _, err := w.WriteString(v); err != nil {
				return err
			}
		}
		return w.WriteByte('\n')
	}
	if err := writeRow(excelHeaders); err != nil {
		_ = f.Close()
		_ = os.Remove(tmpPath)
		return err
	}
	buf := make([]string, len(excelHeaders))
	for _, r := range rows {
		for i, v := range r.cells() {
			buf[i] = fmt.Sprint(v)
		}
		if err := writeRow(buf); err != nil {
			_ = f.Close()
			_ = os.Remove(tmpPath)
			return err
		}
	}
	if err := w.Flush(); err != nil {
		_ = f.Close()
		_ = os.Remove(tmpPath)
		return err
	}
	if err := f.Close(); err != nil {
		_ = os.Remove(tmpPath)
		return err
	}
	if err := os.Rename(tmpPath, outPath); err != nil {
		_ = os.Remove(tmpPath)
		return fmt.Errorf("finalizing TSV file: %w", err)
	}
	color.Green("✔ TSV report written to %s", outPath)
	return nil
}

// WriteGeneSpaceExcel writes the rows (already sorted) to a workbook with a
// GeneSpace summary sheet, a Variants sheet (every variant in the window, in
// MarkerDesignPipeline's FORMATED.COLOURED layout, with CANDIDATE_MARKER) and
// a Legend sheet.
func WriteGeneSpaceExcel(rows []GeneSpaceRow, prof Profile, outPath string, vars variantSheetInput) error {
	f := excelize.NewFile()
	defer f.Close()

	border := []excelize.Border{
		{Type: "left", Color: "CCCCCC", Style: 1},
		{Type: "right", Color: "CCCCCC", Style: 1},
		{Type: "top", Color: "CCCCCC", Style: 1},
		{Type: "bottom", Color: "CCCCCC", Style: 1},
	}
	headerFill := func(hex string) (int, error) {
		return f.NewStyle(&excelize.Style{
			Font:      &excelize.Font{Bold: true, Color: "FFFFFF", Family: "Arial", Size: 10},
			Fill:      excelize.Fill{Type: "pattern", Pattern: 1, Color: []string{hex}},
			Alignment: &excelize.Alignment{Horizontal: "center", Vertical: "center", WrapText: true},
			Border:    border,
		})
	}
	fill := func(hex string, center bool) (int, error) {
		st := &excelize.Style{
			Font:      &excelize.Font{Family: "Arial", Size: 10},
			Alignment: &excelize.Alignment{Vertical: "center"},
			Border:    border,
		}
		if hex != "" {
			st.Fill = excelize.Fill{Type: "pattern", Pattern: 1, Color: []string{hex}}
		}
		if center {
			st.Alignment.Horizontal = "center"
		}
		return f.NewStyle(st)
	}
	headerStyle, err := headerFill("1F3864")
	if err != nil {
		return err
	}
	resHeaderStyle, err := headerFill("385723")
	if err != nil {
		return err
	}
	susHeaderStyle, err := headerFill("833C0C")
	if err != nil {
		return err
	}
	tierStyle := make(map[string]int)
	for _, t := range []Tier{TierA, TierB, TierC, TierD} {
		if tierStyle[t.Code], err = fill(t.Hex, false); err != nil {
			return err
		}
	}

	// ── GeneSpace sheet ──
	const data = "GeneSpace"
	if err := f.SetSheetName("Sheet1", data); err != nil {
		return err
	}
	widths := make([]int, len(excelHeaders))
	if err := f.SetSheetRow(data, "A1", &excelHeaders); err != nil {
		return err
	}
	lastHeader, _ := excelize.CoordinatesToCellName(len(excelHeaders), 1)
	_ = f.SetCellStyle(data, "A1", lastHeader, headerStyle)
	for i, h := range excelHeaders {
		widths[i] = len(h)
	}
	for ri, r := range rows {
		vals := r.cells()
		first, _ := excelize.CoordinatesToCellName(1, ri+2)
		last, _ := excelize.CoordinatesToCellName(len(vals), ri+2)
		if err := f.SetSheetRow(data, first, &vals); err != nil {
			return err
		}
		_ = f.SetCellStyle(data, first, last, tierStyle[r.Tier.Code])
		for ci, v := range vals {
			widths[ci] = max(widths[ci], len(fmt.Sprint(v)))
		}
	}
	for ci, w := range widths {
		name, _ := excelize.ColumnNumberToName(ci + 1)
		_ = f.SetColWidth(data, name, name, float64(min(w+3, 60)))
	}
	_ = f.SetPanes(data, &excelize.Panes{Freeze: true, YSplit: 1, TopLeftCell: "A2", ActivePane: "bottomLeft"})
	lastCell, _ := excelize.CoordinatesToCellName(len(excelHeaders), len(rows)+1)
	_ = f.AutoFilter(data, "A1:"+lastCell, nil)

	// ── Variants sheet ──
	const varSheet = "Variants"
	if _, err := f.NewSheet(varSheet); err != nil {
		return err
	}
	if err := writeVariantsSheet(f, varSheet, vars, variantSheetStyles{
		header: headerStyle, resHeader: resHeaderStyle, susHeader: susHeaderStyle,
	}); err != nil {
		return err
	}

	// ── Legend sheet ──
	const legend = "Legend"
	if _, err := f.NewSheet(legend); err != nil {
		return err
	}
	type section struct {
		head []any
		rows [][]any
		fill []string // per row, colour of column B ("" none); tier rows fill A-C
	}
	sections := []section{
		{head: []any{"Tier", "Label", "Rule"}, rows: [][]any{
			{TierA.Code, TierA.Label, "Variant score >= 3 and Function score >= 2"},
			{TierB.Code, TierB.Label, "Variant score >= 2, or a concordant variant and Function score >= 2"},
			{TierC.Code, TierC.Label, "Function score >= 2, no qualifying concordant variant"},
			{TierD.Code, TierD.Label, "In the window, nothing else"},
		}},
		{head: []any{"Score", "Value", "Meaning"}, rows: [][]any{
			{"Variant score", 4, "Concordant HIGH-impact variant (stop gained, frameshift, splice site, start lost)"},
			{"Variant score", 3, "Concordant MODERATE-impact variant (missense, in-frame indel)"},
			{"Variant score", 2, "Concordant UTR, splice-region or other LOW-impact (non-synonymous) variant"},
			{"Variant score", 1, "Concordant variant in the promoter window upstream of the gene"},
			{"Variant score", 0, "No concordant variant, or only intronic/synonymous/downstream ones"},
			{"Function score", 3, fmt.Sprintf("PRG pass (identity >= %g%%, query cov >= %g%%, subj cov >= %g%%, len >= %d aa, E <= %g) and a strong term", PrgMinIdentity, PrgMinCoverage, PrgMinSubjectCoverage, PrgMinAlignLen, PrgMaxEvalue)},
			{"Function score", 2, "PRG pass or a strong term"},
			{"Function score", 1, "Weak term, weaker PRG hit, or transcription factor"},
			{"Function score", 0, "Nothing"},
			{"Concordant variant", "", "Concordance >= --min-concordance: the mean of the R and S fractions that fit a dominant or recessive pattern (missing calls ignored)"},
		}},
		{head: []any{"GeneSpace column", "", "Meaning"}, rows: [][]any{
			{"# Variants", "", "Variants in the gene body plus the promoter window"},
			{"# Sig SNPs", "", "Of those, effect not upstream, downstream, synonymous, intronic or intergenic"},
			{"# ResNotSus (DOM)", "", "Of those, susceptible lines all one homozygous code that no resistant line has (resistant lines all called; hets allowed): resistance dominant"},
			{"# SusNotRes (REC)", "", "Of those, resistant lines all one homozygous code that no susceptible line has (susceptible lines all called; hets allowed): resistance recessive"},
		}},
		{head: []any{"Variants sheet", "", "Meaning"}, rows: [][]any{
			{"Rows", "", "Every variant in the window (exact coordinates, no promoter margin)"},
			{"CANDIDATE_MARKER", "YES", "Concordant variant: concordance >= --min-concordance"},
			{"Genotype codes", "", "A/C/G/T homozygous SNP; + longer allele, - shorter allele (indel); M R W S Y K SNP het; 0 indel het; N missing"},
			{"REF_CODE", "", "Code of the reference allele"},
			{"INDEL_MULTILEN", "", "TRUE when the site has more than two allele lengths"},
		}},
		{head: []any{"Genotype colour", "Colour", "Meaning"}, rows: [][]any{
			{"Heterozygous", "", "Het code (M R W S Y K 0)"},
			{"Same as REF", "", "Homozygous for the reference allele (code equals REF_CODE)"},
			{"Other call", "", "Any other called genotype"},
			{"Missing", "", "N, not coloured"},
		}, fill: []string{"FFA500", "ADD8E6", "FFFF00", ""}},
		{head: []any{"Trait profile", "", "Description"}, rows: [][]any{{prof.Name, "", prof.Description}}},
	}
	rowNum := 1
	for si, sec := range sections {
		if si > 0 {
			rowNum++ // blank line between sections
		}
		a, _ := excelize.CoordinatesToCellName(1, rowNum)
		c, _ := excelize.CoordinatesToCellName(3, rowNum)
		if err := f.SetSheetRow(legend, a, &sec.head); err != nil {
			return err
		}
		_ = f.SetCellStyle(legend, a, c, headerStyle)
		rowNum++
		for ri, lr := range sec.rows {
			a, _ := excelize.CoordinatesToCellName(1, rowNum)
			if err := f.SetSheetRow(legend, a, &lr); err != nil {
				return err
			}
			if si == 0 {
				c, _ := excelize.CoordinatesToCellName(3, rowNum)
				_ = f.SetCellStyle(legend, a, c, tierStyle[lr[0].(string)])
			}
			if ri < len(sec.fill) && sec.fill[ri] != "" {
				b, _ := excelize.CoordinatesToCellName(2, rowNum)
				id, err := fill(sec.fill[ri], true)
				if err != nil {
					return err
				}
				_ = f.SetCellStyle(legend, b, b, id)
			}
			rowNum++
		}
	}
	_ = f.SetColWidth(legend, "A", "A", 22)
	_ = f.SetColWidth(legend, "B", "B", 16)
	_ = f.SetColWidth(legend, "C", "C", 110)

	idx, _ := f.GetSheetIndex(data)
	f.SetActiveSheet(idx)

	tmpPath := outPath + ".tmp.xlsx"
	if err := f.SaveAs(tmpPath); err != nil {
		_ = os.Remove(tmpPath)
		return fmt.Errorf("saving Excel file: %w", err)
	}
	if err := os.Rename(tmpPath, outPath); err != nil {
		_ = os.Remove(tmpPath)
		return fmt.Errorf("finalizing Excel file: %w", err)
	}
	color.Green("✔ Excel report written to %s", outPath)
	return nil
}
