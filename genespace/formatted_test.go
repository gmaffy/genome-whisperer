package genespace

import (
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/xuri/excelize/v2"
)

func TestSiteCodes(t *testing.T) {
	cases := []struct {
		ref, alt, gt, want string
	}{
		{"A", "G", "A/A", "A"},
		{"A", "G", "G|G", "G"},
		{"A", "G", "A/G", "R"},
		{"A", "G", "0/1", "R"}, // numeric alleles
		{"A", "G", "1/1", "G"},
		{"A", "G", "./.", "N"},
		{"A", "G", "A/.", "N"},
		{"A", "G", "", "N"},
		{"TA", "T", "TA/TA", "+"}, // deletion: REF is the longer allele
		{"TA", "T", "T/T", "-"},
		{"TA", "T", "TA/T", "0"},
		{"T", "TA", "1/1", "+"},
		{"A", "G,*", "*/*", "-"},
		{"A", "C,T", "C/T", "Y"},
		{"A", "AT,G", "G/G", "G"}, // SNP allele at a mixed site
		{"A", "AT,G", "AT/AT", "+"},
		{"A", "AT,G", "A/G", "R"},
	}
	for _, c := range cases {
		if got := newSiteCodes(c.ref, c.alt).code(c.gt); got != c.want {
			t.Errorf("%s>%s %q = %q, want %q", c.ref, c.alt, c.gt, got, c.want)
		}
	}
	if s := newSiteCodes("TA", "T"); s.refCode != '+' || s.multilen {
		t.Errorf("TA>T: refCode %c multilen %v", s.refCode, s.multilen)
	}
	if s := newSiteCodes("TAA", "T,TA"); !s.multilen {
		t.Error("TAA>T,TA should have more than two allele lengths")
	}
}

func TestCodeSplits(t *testing.T) {
	cases := []struct {
		name     string
		res, sus []string
		dom, rec bool // codeSplits(sus, res), codeSplits(res, sus)
	}{
		{"clean split", []string{"G", "G"}, []string{"A", "A"}, true, true},
		{"R het, dominant", []string{"R", "G"}, []string{"A", "A"}, true, false},
		{"S het, recessive", []string{"G", "G"}, []string{"R", "A"}, false, true},
		{"S missing: ignored for DOM, fails REC", []string{"G", "G"}, []string{"A", "N"}, true, false},
		{"R missing: fails DOM, ignored for REC", []string{"G", "N"}, []string{"A", "A"}, false, true},
		{"S mixed", []string{"G", "G"}, []string{"A", "G"}, false, false},
		{"no split", []string{"A", "A"}, []string{"A", "A"}, false, false},
		{"all S missing", []string{"G"}, []string{"N"}, false, false},
	}
	for _, c := range cases {
		if got := codeSplits(c.sus, c.res); got != c.dom {
			t.Errorf("%s: ResNotSus = %v, want %v", c.name, got, c.dom)
		}
		if got := codeSplits(c.res, c.sus); got != c.rec {
			t.Errorf("%s: SusNotRes = %v, want %v", c.name, got, c.rec)
		}
	}
}

func TestIsSigEffect(t *testing.T) {
	for eff, want := range map[string]bool{
		"missense_variant":      true,
		"STOP_GAINED":           true,
		"synonymous_variant":    false,
		"intron_variant":        false,
		"upstream_gene_variant": false,
		"DOWNSTREAM":            false,
		"intergenic_region":     false,
		"synonymous_variant&splice_region_variant": true,
		"": false,
	} {
		if got := isSigEffect(eff); got != want {
			t.Errorf("isSigEffect(%q) = %v, want %v", eff, got, want)
		}
	}
}

func sheetRows(t *testing.T, f *excelize.File, sheet string) [][]string {
	t.Helper()
	rows, err := f.GetRows(sheet)
	if err != nil {
		t.Fatalf("sheet %s: %v", sheet, err)
	}
	return rows
}

func TestGeneSpaceWorkbookLayout(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff3", strings.Join([]string{
		"1\t.\tgene\t1000\t2000\t.\t+\t.\tID=g1",
		"1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=g1.1;Parent=g1",
	}, "\n")+"\n")
	// 600: promoter window of g1 but before the QTL start (900): counted, not listed.
	vt := write(t, dir, "v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tQUAL\tTYPE\tO1.GT\tS1.GT\tR1.GT\tR2.GT\tS2.GT\tSNPEFF_EFFECT\tSNPEFF_IMPACT\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID",
		"1\t600\tC\tT\t50\tSNP\tC/C\tC/C\tT/T\tT/T\tC/C\tupstream_gene_variant\tMODIFIER\tg1\tg1.1",
		"1\t1200\tA\tG\t60\tSNP\tA/G\tA/A\tA/G\tG/G\tA/A\tmissense_variant\tMODERATE\tg1\tg1.1",
		"1\t1500\tC\tT\t70\tSNP\tC/C\tC/T\tT/T\tT/T\tC/C\tsynonymous_variant\tLOW\tg1\tg1.1",
		"1\t1800\tTA\tT\t80\tINDEL\t./.\tTA/TA\tTA/T\tTA/TA\tTA/TA\tintron_variant\tMODIFIER\tg1\tg1.1",
	}, "\n")+"\n")
	desc := write(t, dir, "d.tsv", "g1\tdisease resistance protein RPP13\n")
	prg := write(t, dir, "p.tsv", "QseqID\tQlen\tSseqID\tSlen\tPercIdent\tLength\tEval\ng1.1\t900\t1\t900\t75\t880\t1e-100\n")

	rows, path, err := GeneSpace(Options{
		GFF: gff, VariantTable: vt, Chrom: "1", Start: 900, Stop: 5000,
		ResLines: []string{"R1", "R2"}, SusLines: []string{"S1", "S2"},
		DescFile: desc, PrgFile: prg, OutDir: filepath.Join(dir, "out"),
		MinConcordance: 0.9, PromoterLength: 500,
	})
	if err != nil {
		t.Fatal(err)
	}
	g := rows[0]
	// 600 upstream: DOM+REC; 1200: DOM only (R1 het); 1500: REC only (S1 het);
	// 1800: neither (R1 het indel, but S lines are the same homozygote as R2).
	if g.NumVariants != 4 || g.NumSig != 1 || g.NumResNotSus != 2 || g.NumSusNotRes != 2 {
		t.Errorf("counts: variants %d sig %d dom %d rec %d, want 4 1 2 2",
			g.NumVariants, g.NumSig, g.NumResNotSus, g.NumSusNotRes)
	}

	f, err := excelize.OpenFile(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if got := f.GetSheetList(); !slices.Equal(got, []string{"GeneSpace", "Variants", "Legend"}) {
		t.Errorf("sheets = %v", got)
	}

	gs := sheetRows(t, f, "GeneSpace")
	if !slices.Equal(gs[0], excelHeaders) {
		t.Errorf("GeneSpace header = %v", gs[0])
	}
	if want := []string{"g1", "1", "1000", "2000", "75", "880/900", "1E-100",
		"disease resistance protein RPP13", "4", "1", "2", "2", g.Tier.Code}; !slices.Equal(gs[1], want) {
		t.Errorf("GeneSpace row = %v, want %v", gs[1], want)
	}

	vs := sheetRows(t, f, "Variants")
	wantHdr := []string{"CHROM", "POS", "CANDIDATE_MARKER", "REF", "ALT", "QUAL", "TYPE",
		"R1.GT", "R2.GT", "S1.GT", "S2.GT", "O1.GT",
		"SNPEFF_EFFECT", "SNPEFF_IMPACT", "SNPEFF_GENE_NAME", "SNPEFF_TRANSCRIPT_ID",
		"PercIdent", "MATCH_LEN/QLEN", "Eval", "Description", "REF_CODE", "INDEL_MULTILEN"}
	if !slices.Equal(vs[0], wantHdr) {
		t.Fatalf("Variants header = %v\nwant %v", vs[0], wantHdr)
	}
	if len(vs) != 4 {
		t.Fatalf("Variants rows = %d, want 3 in the window plus the header: %v", len(vs)-1, vs)
	}
	col := map[string]int{}
	for i, h := range vs[0] {
		col[h] = i
	}
	cell := func(r int, name string) string {
		if c := col[name]; c < len(vs[r]) {
			return vs[r][c]
		}
		return ""
	}
	type want struct{ pos, cand, r1, r2, s1, o1, refCode, multilen string }
	for i, w := range []want{
		{"1200", "YES", "R", "G", "A", "R", "A", "FALSE"},
		{"1500", "YES", "T", "T", "Y", "C", "C", "FALSE"},
		{"1800", "", "0", "+", "+", "N", "+", "FALSE"},
	} {
		r := i + 1
		got := want{cell(r, "POS"), cell(r, "CANDIDATE_MARKER"), cell(r, "R1.GT"), cell(r, "R2.GT"),
			cell(r, "S1.GT"), cell(r, "O1.GT"), cell(r, "REF_CODE"), cell(r, "INDEL_MULTILEN")}
		if got != w {
			t.Errorf("Variants row %d = %+v, want %+v", r, got, w)
		}
		if cell(r, "PercIdent") != "75" || cell(r, "MATCH_LEN/QLEN") != "880/900" ||
			cell(r, "Description") != "disease resistance protein RPP13" {
			t.Errorf("Variants row %d annotation: %v", r, vs[r])
		}
	}
	if p, err := f.GetPanes("Variants"); err != nil || !p.Freeze || p.XSplit != 3 || p.YSplit != 1 {
		t.Errorf("Variants panes = %+v (%v), want CHROM, POS, CANDIDATE_MARKER and the header frozen", p, err)
	}
	cf, err := f.GetConditionalFormats("Variants")
	if err != nil || len(cf) == 0 {
		t.Errorf("Variants sheet has no genotype colouring (%v)", err)
	}
	legend := sheetRows(t, f, "Legend")
	var flat []string
	for _, r := range legend {
		flat = append(flat, strings.Join(r, "|"))
	}
	for _, s := range []string{"CANDIDATE_MARKER", "# ResNotSus (DOM)", "# SusNotRes (REC)", "Heterozygous"} {
		if !strings.Contains(strings.Join(flat, "\n"), s) {
			t.Errorf("Legend lacks %q", s)
		}
	}
}

// Each sample's AD follows its GT; per-sample DP and GQ are dropped, and a
// site-level DP is kept.
func TestVariantsSheetADNextToGT(t *testing.T) {
	header := []string{"CHROM", "POS", "REF", "ALT", "DP", "O1.GT", "O1.AD", "O1.DP", "O1.GQ",
		"S1.GT", "S1.AD", "S1.DP", "S1.GQ", "R1.GT", "R1.AD", "R1.DP", "R1.GQ", "SNPEFF_GENE_NAME",
		"PercIdent", "MATCH_LEN/QLEN", "Eval", "Description"}
	cols := variantColumns(header, []string{"R1.GT"}, []string{"S1.GT"})
	var names []string
	for _, c := range cols {
		names = append(names, c.name)
	}
	want := []string{"CHROM", "POS", "CANDIDATE_MARKER", "REF", "ALT",
		"R1.GT", "R1.AD", "S1.GT", "S1.AD", "O1.GT", "O1.AD", "DP", "SNPEFF_GENE_NAME",
		"PercIdent", "MATCH_LEN/QLEN", "Eval", "Description", "REF_CODE", "INDEL_MULTILEN"}
	if !slices.Equal(names, want) {
		t.Errorf("columns = %v\nwant %v", names, want)
	}
	for _, c := range cols {
		if strings.HasSuffix(c.name, ".AD") && c.kind != colSource {
			t.Errorf("%s kind = %v, want source (copied as is)", c.name, c.kind)
		}
	}
}

// A table that already has PRG and description columns (from CreateSuperVcf)
// keeps them in place and gets no second copy.
func TestVariantsSheetKeepsTableAnnotation(t *testing.T) {
	header := []string{"CHROM", "POS", "REF", "ALT", "R1.GT", "S1.GT", "SNPEFF_GENE_NAME",
		"PercIdent", "MATCH_LEN/QLEN", "Eval", "Description"}
	cols := variantColumns(header, []string{"R1.GT"}, []string{"S1.GT"})
	var names []string
	for _, c := range cols {
		names = append(names, c.name)
	}
	want := []string{"CHROM", "POS", "CANDIDATE_MARKER", "REF", "ALT", "R1.GT", "S1.GT", "SNPEFF_GENE_NAME",
		"PercIdent", "MATCH_LEN/QLEN", "Eval", "Description", "REF_CODE", "INDEL_MULTILEN"}
	if !slices.Equal(names, want) {
		t.Errorf("columns = %v\nwant %v", names, want)
	}
}
