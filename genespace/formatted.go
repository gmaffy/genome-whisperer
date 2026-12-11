package genespace

// One-letter genotype codes, the RES_NOT_SUS / SUS_NOT_RES split tests and the
// Variants sheet, in the layout of MarkerDesignPipeline's FORMATED.COLOURED
// workbook. This is GeneSpace's own copy so the two tools can change
// independently.

import (
	"fmt"
	"math"
	"slices"
	"strconv"
	"strings"

	"github.com/fatih/color"
	"github.com/xuri/excelize/v2"
)

// codeIUPAC maps the sorted, distinct one-letter codes of a het call to its code.
var codeIUPAC = map[string]string{
	"AC": "M", "AG": "R", "AT": "W", "CG": "S", "CT": "Y", "GT": "K", "+-": "0",
}

// hetCodes are the one-letter codes of heterozygous calls.
const hetCodes = "MRWSYK0"

// siteCodes holds the one-letter code of every allele at a site.
type siteCodes struct {
	alleles  []string        // REF then ALTs, in VCF order (for numeric GT indices)
	codes    map[string]byte // allele -> code
	refCode  byte
	multilen bool // more than two allele lengths (indels of several sizes)
}

// newSiteCodes codes each allele of a site: a single base for SNP alleles, '+'
// for an allele longer than the shortest, '-' for the shortest allele at an
// indel and for '*' (spanning deletion).
func newSiteCodes(ref, alt string) siteCodes {
	all := []string{ref}
	if alt != "" {
		for a := range strings.SplitSeq(alt, ",") {
			all = append(all, strings.TrimSpace(a))
		}
	}
	var alleles []string
	for _, a := range all {
		if a != "*" && a != "" {
			alleles = append(alleles, a)
		}
	}
	lengths := map[int]bool{}
	minLen := math.MaxInt
	for _, a := range alleles {
		lengths[len(a)] = true
		minLen = min(minLen, len(a))
	}
	shortest := 0
	for _, a := range alleles {
		if len(a) == minLen {
			shortest++
		}
	}
	codes := map[string]byte{"*": '-'}
	for _, a := range alleles {
		switch {
		case len(a) > minLen:
			codes[a] = '+'
		case len(a) == 1 && (len(lengths) == 1 || shortest > 1):
			codes[a] = strings.ToUpper(a)[0] // SNP allele (incl. SNP alleles at mixed sites)
		default:
			codes[a] = '-'
		}
	}
	rc, ok := codes[ref]
	if !ok {
		rc = 'N'
	}
	return siteCodes{alleles: all, codes: codes, refCode: rc, multilen: len(lengths) > 2}
}

// code returns the one-letter code of a genotype: the allele code for a
// homozygous call, an IUPAC code for a SNP het, '0' for an indel het, and "N"
// for a missing or partly missing call or one that has no code. Alleles may be
// bases ("A/G") or indices into REF,ALT ("0/1"); phasing is ignored.
func (s siteCodes) code(gt string) string {
	gt = strings.TrimSpace(gt)
	if gt == "" {
		return "N"
	}
	var called []byte
	for a := range strings.SplitSeq(strings.ReplaceAll(gt, "|", "/"), "/") {
		if i, err := strconv.Atoi(a); err == nil && i >= 0 && i < len(s.alleles) {
			a = s.alleles[i]
		}
		c, ok := s.codes[a]
		if !ok {
			return "N"
		}
		called = append(called, c)
	}
	slices.Sort(called)
	called = slices.Compact(called)
	if len(called) == 1 {
		return string(called)
	}
	if c := codeIUPAC[string(called)]; c != "" {
		return c
	}
	return "N"
}

func (s siteCodes) codesOf(gts []string) []string {
	out := make([]string, len(gts))
	for i, g := range gts {
		out[i] = s.code(g)
	}
	return out
}

// codeSplits reports whether the called codes in a are one homozygous code
// that b, fully called, never carries (b may be het). codeSplits(sus, res) is
// RES_NOT_SUS (resistance dominant); codeSplits(res, sus) is SUS_NOT_RES
// (resistance recessive).
func codeSplits(a, b []string) bool {
	call := ""
	for _, g := range a {
		if g == "N" {
			continue
		}
		if call != "" && g != call {
			return false
		}
		call = g
	}
	if call == "" || strings.Contains(hetCodes, call) {
		return false
	}
	for _, g := range b {
		if g == "N" || g == call {
			return false
		}
	}
	return true
}

// ─── Variants sheet ──────────────────────────────────────────────────────────

// maxExcelRows is the most data rows a sheet holds below its header.
const maxExcelRows = 1048575

type varColKind int

const (
	colSource varColKind = iota // a column of the variant table
	colGT                       // a <sample>.GT column, written as a one-letter code
	colCandidate
	colPrgIdent
	colPrgMatch
	colPrgEval
	colDesc
	colRefCode
	colMultilen
)

type varCol struct {
	name string
	kind varColKind
	src  int // index into the variant table row
	res  bool
	sus  bool
}

// variantColumns lays out the Variants sheet: CHROM, POS, CANDIDATE_MARKER,
// REF, ALT, QUAL, TYPE, resistant then susceptible then other genotypes (each
// followed by its sample's AD), the remaining table columns in their order
// (per-sample DP and GQ dropped), PRG and description columns when the
// table has none, then REF_CODE and INDEL_MULTILEN.
func variantColumns(header, resCols, susCols []string) []varCol {
	used := make([]bool, len(header))
	find := func(name string) int {
		for i, h := range header {
			if !used[i] && strings.EqualFold(h, name) {
				return i
			}
		}
		return -1
	}
	var cols []varCol
	take := func(name string, kind varColKind) {
		if i := find(name); i >= 0 {
			used[i] = true
			cols = append(cols, varCol{name: header[i], kind: kind, src: i,
				res: slices.Contains(resCols, header[i]), sus: slices.Contains(susCols, header[i])})
		}
	}
	take("CHROM", colSource)
	take("POS", colSource)
	cols = append(cols, varCol{name: "CANDIDATE_MARKER", kind: colCandidate})
	for _, c := range []string{"REF", "ALT", "QUAL", "TYPE"} {
		take(c, colSource)
	}
	// takeGT takes a genotype column and, right after it, its sample's AD.
	takeGT := func(name string) {
		i := find(name)
		if i < 0 {
			return
		}
		take(header[i], colGT)
		if sample, ok := cutSuffixFold(header[i], ".GT"); ok {
			take(sample+".AD", colSource)
		}
	}
	for _, c := range resCols {
		takeGT(c)
	}
	for _, c := range susCols {
		takeGT(c)
	}
	for i, h := range header {
		if !used[i] && strings.HasSuffix(h, ".GT") {
			takeGT(h)
		}
	}
	// Per-sample depth and genotype quality are left out of the sheet.
	for i, h := range header {
		if _, ok := cutSuffixFold(h, ".DP"); ok {
			used[i] = true
		} else if _, ok := cutSuffixFold(h, ".GQ"); ok {
			used[i] = true
		}
	}
	hasPrg, hasDesc := false, false
	for i, h := range header {
		if used[i] {
			continue
		}
		switch {
		case strings.EqualFold(h, "PercIdent"):
			hasPrg = true
		case strings.EqualFold(h, "Description"):
			hasDesc = true
		}
		used[i] = true
		cols = append(cols, varCol{name: h, kind: colSource, src: i})
	}
	if !hasPrg {
		cols = append(cols,
			varCol{name: "PercIdent", kind: colPrgIdent},
			varCol{name: "MATCH_LEN/QLEN", kind: colPrgMatch},
			varCol{name: "Eval", kind: colPrgEval})
	}
	if !hasDesc {
		cols = append(cols, varCol{name: "Description", kind: colDesc})
	}
	return append(cols, varCol{name: "REF_CODE", kind: colRefCode}, varCol{name: "INDEL_MULTILEN", kind: colMultilen})
}

// cutSuffixFold strips suffix from s, ignoring case, and reports whether s
// had it after a non-empty prefix.
func cutSuffixFold(s, suffix string) (string, bool) {
	if len(s) <= len(suffix) || !strings.EqualFold(s[len(s)-len(suffix):], suffix) {
		return s, false
	}
	return s[:len(s)-len(suffix)], true
}

// variantSheetInput is what the Variants sheet needs.
type variantSheetInput struct {
	header    []string
	resCols   []string
	susCols   []string
	variants  []Variant // in the QTL window, sorted
	candidate []bool    // per variant: concordance >= --min-concordance
	// annotation returns the PRG hit and description of a variant's gene, used
	// only when the table has no PRG or description columns.
	annotation func(v Variant) (*PrgHit, string)
}

type variantSheetStyles struct {
	header, resHeader, susHeader int
}

// writeVariantsSheet streams every variant in the window to sheet, genotypes as
// one-letter codes coloured like MarkerDesignPipeline's FORMATED.COLOURED
// workbook (het orange, REF_CODE light blue, any other call yellow).
func writeVariantsSheet(f *excelize.File, sheet string, in variantSheetInput, st variantSheetStyles) error {
	cols := variantColumns(in.header, in.resCols, in.susCols)
	vars, cand := in.variants, in.candidate
	if len(vars) > maxExcelRows {
		color.Yellow("⚠ %d variants in the window; the Variants sheet holds the first %d", len(vars), maxExcelRows)
		vars, cand = vars[:maxExcelRows], cand[:maxExcelRows]
	}

	// Build every row first: columns where every value is a number are
	// written as numbers.
	rows := make([][]string, len(vars))
	multi := make([]bool, len(vars))
	for r, v := range vars {
		sc := newSiteCodes(v.REF, v.ALT)
		multi[r] = sc.multilen
		var prg *PrgHit
		desc := ""
		if in.annotation != nil {
			prg, desc = in.annotation(v)
		}
		row := make([]string, len(cols))
		for c, col := range cols {
			src := ""
			if col.src >= 0 && col.src < len(v.Row) {
				src = v.Row[col.src]
			}
			switch col.kind {
			case colSource:
				row[c] = src
			case colGT:
				row[c] = sc.code(src)
			case colCandidate:
				if cand[r] {
					row[c] = "YES"
				}
			case colPrgIdent, colPrgMatch, colPrgEval:
				row[c] = "NA"
				if prg != nil {
					switch col.kind {
					case colPrgIdent:
						row[c] = strconv.FormatFloat(prg.PercIdent, 'f', -1, 64)
					case colPrgMatch:
						row[c] = fmt.Sprintf("%d/%d", prg.Length, prg.Qlen)
					default:
						row[c] = strconv.FormatFloat(prg.Eval, 'g', -1, 64)
					}
				}
			case colDesc:
				row[c] = "NA"
				if desc != "" {
					row[c] = desc
				}
			case colRefCode:
				row[c] = string(sc.refCode)
			}
		}
		rows[r] = row
	}
	numeric := make([]bool, len(cols))
	for c, col := range cols {
		if col.kind != colSource {
			continue
		}
		numeric[c] = true
		for _, row := range rows {
			if row[c] == "" {
				continue
			}
			if v, err := strconv.ParseFloat(row[c], 64); err != nil || math.IsInf(v, 0) || math.IsNaN(v) {
				numeric[c] = false
				break
			}
		}
	}

	// Conditional formatting must be set before the stream writer takes over.
	var gtCols []string
	refCol := ""
	for c, col := range cols {
		name, _ := excelize.ColumnNumberToName(c + 1)
		switch col.kind {
		case colGT:
			gtCols = append(gtCols, name)
		case colRefCode:
			refCol = name
		}
	}
	if len(rows) > 0 && len(gtCols) > 0 {
		last := len(rows) + 1
		ranges := make([]string, len(gtCols))
		for i, c := range gtCols {
			ranges[i] = fmt.Sprintf("%s2:%s%d", c, c, last)
		}
		cell := gtCols[0] + "2"
		het := make([]string, len(hetCodes))
		for i, h := range hetCodes {
			het[i] = fmt.Sprintf(`%s="%c"`, cell, h)
		}
		var opts []excelize.ConditionalFormatOptions
		for _, rule := range [][2]string{
			{"OR(" + strings.Join(het, ",") + ")", "FFA500"},
			{fmt.Sprintf("EXACT(%s,$%s2)", cell, refCol), "ADD8E6"},
			{cell + `<>"N"`, "FFFF00"},
		} {
			style, err := f.NewConditionalStyle(&excelize.Style{Fill: excelize.Fill{Type: "pattern", Pattern: 1, Color: []string{rule[1]}}})
			if err != nil {
				return err
			}
			opts = append(opts, excelize.ConditionalFormatOptions{Type: "formula", Criteria: rule[0], Format: &style})
		}
		if err := f.SetConditionalFormat(sheet, strings.Join(ranges, " "), opts); err != nil {
			return err
		}
	}

	sw, err := f.NewStreamWriter(sheet)
	if err != nil {
		return err
	}
	for c, col := range cols {
		w := float64(max(len(col.name)+2, 8))
		switch {
		case col.kind == colGT:
			w = float64(min(max(len(col.name)+2, 6), 14))
		case col.kind == colDesc || strings.EqualFold(col.name, "Description"):
			w = 50
		}
		_ = sw.SetColWidth(c+1, c+1, min(w, 40))
	}
	hdr := make([]any, len(cols))
	for c, col := range cols {
		s := st.header
		switch {
		case col.res:
			s = st.resHeader
		case col.sus:
			s = st.susHeader
		}
		hdr[c] = excelize.Cell{StyleID: s, Value: col.name}
	}
	// Panes must be set on the stream writer before any row.
	if err := sw.SetPanes(&excelize.Panes{Freeze: true, XSplit: 3, YSplit: 1, TopLeftCell: "D2", ActivePane: "bottomRight"}); err != nil {
		return err
	}
	if err := sw.SetRow("A1", hdr); err != nil {
		return err
	}
	cells := make([]any, len(cols))
	for r, row := range rows {
		for c, v := range row {
			switch {
			case cols[c].kind == colMultilen:
				cells[c] = multi[r]
			case v == "":
				cells[c] = nil
			case numeric[c]:
				cells[c], _ = strconv.ParseFloat(v, 64)
			default:
				cells[c] = v
			}
		}
		name, _ := excelize.CoordinatesToCellName(1, r+2)
		if err := sw.SetRow(name, cells); err != nil {
			return err
		}
	}
	if err := sw.Flush(); err != nil {
		return err
	}
	last, _ := excelize.CoordinatesToCellName(len(cols), len(rows)+1)
	_ = f.AutoFilter(sheet, "A1:"+last, nil)
	return nil
}
