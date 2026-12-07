package genespace

import (
	"compress/gzip"
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"github.com/xuri/excelize/v2"
)

func TestNormGT(t *testing.T) {
	cases := []struct {
		in      string
		a, b    string
		missing bool
	}{
		{"0/1", "0", "1", false},
		{"1/0", "0", "1", false},
		{"1|0", "0", "1", false},
		{"1", "1", "1", false},
		{".", "", "", true},
		{"./.", "", "", true},
		{"./1", "", "", true},
		{"", "", "", true},
		{"0/1/1", "", "", true},
	}
	for _, c := range cases {
		a, b, ok := normGT(c.in)
		if ok == c.missing || a != c.a || b != c.b {
			t.Errorf("normGT(%q) = %q,%q,%v", c.in, a, b, ok)
		}
	}
}

func TestTestSNP(t *testing.T) {
	cases := []struct {
		name     string
		res, sus []string
		conc     float64
		mode     string
		allele   string
		testable bool
	}{
		{"both modes fit", []string{"1/1", "1/1"}, []string{"0/0", "0/0"}, 1, "DOM/REC", "1", true},
		{"dominant with het R", []string{"0/1", "1/1"}, []string{"0/0", "0/0"}, 1, "DOM", "1", true},
		{"recessive", []string{"1/1", "1/1"}, []string{"0/1", "0/0"}, 1, "REC", "1", true},
		{"ref allele resistant", []string{"0/0", "0/0"}, []string{"1/1", "1/1"}, 1, "DOM/REC", "0", true},
		{"unordered het", []string{"1/0", "0|1"}, []string{"0/0"}, 1, "DOM", "1", true},
		{"missing ignored", []string{"1/1", "./."}, []string{"0/0", "0/0"}, 1, "DOM/REC", "1", true},
		{"monomorphic", []string{"0/0", "0/0", "0/0"}, []string{"0/0"}, 0.5, "DOM/REC", "0", true},
		{"no sus calls", []string{"1/1"}, []string{"./."}, 0, "", "", false},
		{"low call rate", []string{"1/1", ".", "."}, []string{"0/0", "."}, 0, "", "", false},
	}
	for _, c := range cases {
		got := testSNP(c.res, c.sus)
		if got.Testable != c.testable || abs(got.Concordance-c.conc) > 1e-9 || got.Mode != c.mode || got.Allele != c.allele {
			t.Errorf("%s: got %+v", c.name, got)
		}
	}

	// One mismatching S line out of two must not be hidden by a large R group.
	got := testSNP([]string{"1/1", "1/1", "1/1", "1/1", "1/1", "1/1", "1/1", "1/1"}, []string{"0/0", "1/1"})
	if got.Concordance >= 0.9 {
		t.Errorf("unbalanced groups: concordance %v should be < 0.9", got.Concordance)
	}
}

func abs(x float64) float64 {
	if x < 0 {
		return -x
	}
	return x
}

func TestProfileTerms(t *testing.T) {
	p, err := GetProfile(DefaultProfile)
	if err != nil {
		t.Fatal(err)
	}
	cases := []struct {
		desc             string
		strong, weak, tf bool
	}{
		{"MFS superfamily transporter", false, false, false},
		{"organic cation transporter", false, false, false},
		{"spinach-type protein", false, false, false},
		{"40S ribosomal protein S6 RPS6", false, false, false},
		{"WRKY transcription factor 33", false, false, true},
		{"ethylene-responsive transcription factor ERF118", false, false, true},
		{"MLO-like protein 1", true, false, false},
		{"eukaryotic translation initiation factor 4E-1", true, false, false},
		{"disease resistance protein RPP13", true, false, false},
		{"putative NBS-LRR protein", true, false, false},
		{"LRR receptor-like serine/threonine-protein kinase FLS2", true, true, false},
		{"basic form of pathogenesis-related protein 1", false, true, false},
	}
	for _, c := range cases {
		s, w, f := matchTerms(p.Strong, c.desc), matchTerms(p.Weak, c.desc), matchTerms(p.TF, c.desc)
		if (len(s) > 0) != c.strong || (len(w) > 0) != c.weak || (len(f) > 0) != c.tf {
			t.Errorf("%q: strong=%v weak=%v tf=%v", c.desc, s, w, f)
		}
	}
	if _, err := GetProfile("nope"); err == nil || !strings.Contains(err.Error(), DefaultProfile) {
		t.Errorf("unknown profile error should list available profiles, got %v", err)
	}
}

func TestImpactScore(t *testing.T) {
	cases := []struct {
		impact, effect string
		upstream       bool
		want           int
	}{
		{"HIGH", "STOP_GAINED", false, 4},
		{"MODERATE", "NON_SYNONYMOUS_CODING", false, 3},
		{"LOW", "SYNONYMOUS_CODING", false, 0},
		{"LOW", "SPLICE_SITE_REGION", false, 2},
		{"MODIFIER", "UTR_5_PRIME", false, 2},
		{"MODIFIER", "INTRON", false, 0},
		{"", "FRAME_SHIFT", false, 4},
		{"HIGH", "STOP_GAINED", true, 1},
	}
	for _, c := range cases {
		if got := impactScore(c.impact, c.effect, c.upstream); got != c.want {
			t.Errorf("impactScore(%q,%q,%v) = %d, want %d", c.impact, c.effect, c.upstream, got, c.want)
		}
	}
}

func TestClassifyTier(t *testing.T) {
	cases := []struct {
		v, f, n int
		want    string
	}{
		{4, 2, 1, "A"},
		{3, 3, 1, "A"},
		{4, 1, 1, "B"},
		{2, 0, 1, "B"},
		{0, 2, 1, "B"}, // intronic concordant + strong function
		{1, 2, 1, "B"},
		{0, 3, 0, "C"},
		{1, 1, 1, "D"},
		{0, 0, 0, "D"},
	}
	for _, c := range cases {
		if got := ClassifyTier(c.v, c.f, c.n).Code; got != c.want {
			t.Errorf("ClassifyTier(%d,%d,%d) = %s, want %s", c.v, c.f, c.n, got, c.want)
		}
	}
}

func TestFunctionScore(t *testing.T) {
	pass := &PrgHit{PercIdent: 60, Coverage: 90, Eval: 1e-50}
	weak := &PrgHit{PercIdent: 30, Coverage: 20, Eval: 1e-5}
	x := []string{"x"}
	cases := []struct {
		prg            *PrgHit
		strong, wk, tf []string
		want           int
	}{
		{pass, x, nil, nil, 3},
		{pass, nil, nil, nil, 2},
		{nil, x, nil, nil, 2},
		{weak, nil, nil, nil, 1},
		{nil, nil, x, nil, 1},
		{nil, nil, nil, x, 1},
		{nil, nil, nil, nil, 0},
	}
	for i, c := range cases {
		if got := functionScore(c.prg, c.strong, c.wk, c.tf); got != c.want {
			t.Errorf("case %d: got %d want %d", i, got, c.want)
		}
	}
}

func write(t *testing.T, dir, name, content string) string {
	t.Helper()
	p := filepath.Join(dir, name)
	if err := os.WriteFile(p, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}
	return p
}

func TestLoadGenes(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff", strings.Join([]string{
		"##gff-version 3",
		"1\t.\tgene\t100\t400\t.\t+\t.\tID=g1",
		"1\t.\tmRNA\t100\t300\t.\t+\t.\tID=g1.1;Parent=g1",
		"1\t.\tmRNA\t150\t400\t.\t+\t.\tID=g1.2;Parent=g1",
		"1\t.\tmRNA\t900\t1000\t.\t-\t.\tbroken-attribute",
		"1\t.\tmRNA\t5000\t6000\t.\t-\t.\tID=g3.1;Parent=g3",
		"2\t.\tmRNA\t100\t200\t.\t+\t.\tID=g4.1;Parent=g4",
	}, "\n"))

	// Window 350-5500 overlaps g1 (starts before the window) and g3.
	genes, err := loadGenes(gff, "1", 350, 5500)
	if err != nil {
		t.Fatal(err)
	}
	if len(genes) != 2 || genes[0].ID != "g1" || genes[1].ID != "g3" {
		t.Fatalf("got %+v", genes)
	}
	g := genes[0]
	if g.Start != 100 || g.Stop != 400 || len(g.Transcripts) != 2 || g.Strand != "+" {
		t.Errorf("isoforms not collapsed: %+v", g)
	}
}

// TestGeneSpaceEndToEnd runs the whole pipeline on a small fixture and reads
// the workbook back.
func TestGeneSpaceEndToEnd(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff", strings.Join([]string{
		"1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=nlr.1;Parent=nlr",       // NLR + missense → A
		"1\t.\tmRNA\t3000\t4000\t.\t-\t.\tID=mlo.1;Parent=mlo",       // S-gene, recessive stop → A
		"1\t.\tmRNA\t6000\t7000\t.\t+\t.\tID=prom.1;Parent=prom",     // promoter variant only → D
		"1\t.\tmRNA\t8000\t9000\t.\t+\t.\tID=tf.1;Parent=tf",         // TF, no variants → D
		"1\t.\tmRNA\t10000\t11000\t.\t+\t.\tID=super.1;Parent=super", // "superfamily", non-concordant → D
	}, "\n"))
	vt := write(t, dir, "v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tR1.GT\tR2.GT\tS1.GT\tS2.GT\tSNPEFF_EFFECT\tSNPEff_IMPACT",
		"1\t1500\tA\tG\t0/1\t1/1\t0/0\t0/0\tNON_SYNONYMOUS_CODING\tMODERATE",
		"1\t3500\tC\tT\t1/1\t1/1\t0/1\t0/0\tSTOP_GAINED\tHIGH",
		"1\t5500\tC\tT\t1/1\t1/1\t0/0\t0/0\tUPSTREAM\tMODIFIER",
		"1\t10500\tG\tA\t0/1\t0/0\t0/1\t0/0\tNON_SYNONYMOUS_CODING\tMODERATE",
		"2\t1500\tA\tG\t1/1\t1/1\t0/0\t0/0\tSTOP_GAINED\tHIGH",
	}, "\n"))
	desc := write(t, dir, "d.tsv", strings.Join([]string{
		"nlr\tdisease resistance protein RPP13",
		"mlo.1\tMLO-like protein 6",
		"tf\tWRKY transcription factor 33",
		"super\tMFS superfamily transporter",
	}, "\n"))
	prg := write(t, dir, "p.tsv", "QseqID\tQlen\tSseqID\tSlen\tPercIdent\tLength\tEval\nnlr.1\t900\t1\t900\t75\t880\t1e-100\n")

	rows, path, err := GeneSpace(Options{
		GFF: gff, VariantTable: vt, Chrom: "1", Start: 0, Stop: 20000,
		ResLines: []string{"R1", " R2"}, SusLines: []string{"S1.GT", "S2"},
		DescFile: desc, PrgFile: prg, OutDir: filepath.Join(dir, "out"),
		MinConcordance: 0.9, PromoterLength: 2000,
	})
	if err != nil {
		t.Fatal(err)
	}

	byGene := map[string]GeneSpaceRow{}
	for _, r := range rows {
		byGene[r.Gene] = r
	}
	check := func(gene, tier string, vs, fs int) {
		t.Helper()
		r := byGene[gene]
		if r.Tier.Code != tier || r.VariantScore != vs || r.FunctionScore != fs {
			t.Errorf("%s: tier=%s variant=%d function=%d, want %s/%d/%d (%+v)",
				gene, r.Tier.Code, r.VariantScore, r.FunctionScore, tier, vs, fs, r)
		}
	}
	check("nlr", "A", 3, 3)
	check("mlo", "A", 4, 2)
	check("prom", "D", 1, 0)
	check("tf", "D", 0, 1)
	check("super", "D", 0, 0)
	if byGene["mlo"].BestMode != "REC" {
		t.Errorf("mlo mode = %q, want REC", byGene["mlo"].BestMode)
	}
	if byGene["super"].NumVariants != 1 || byGene["super"].NumConcordant != 0 {
		t.Errorf("super: %+v", byGene["super"])
	}
	if rows[0].Gene != "mlo" || rows[1].Gene != "nlr" {
		t.Errorf("sort order: %s, %s", rows[0].Gene, rows[1].Gene)
	}

	f, err := excelize.OpenFile(path)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	xr, err := f.GetRows("GeneSpace")
	if err != nil {
		t.Fatal(err)
	}
	if len(xr) != 6 || xr[0][0] != "Gene" || xr[1][0] != "mlo" || xr[1][len(xr[1])-2] != "A" {
		t.Errorf("unexpected sheet contents: %v", xr[:2])
	}
	if filepath.Base(path) != "GeneSpace_1_0-20000.xlsx" {
		t.Errorf("output name %s", path)
	}
}

func TestGeneSpaceErrors(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff", "1\t.\tmRNA\t1\t10\t.\t+\t.\tID=a.1;Parent=a\n")
	vt := write(t, dir, "v.tsv", "CHROM\tPOS\tR1.GT\tS1.GT\n1\t5\t1/1\t0/0\n")
	base := Options{GFF: gff, VariantTable: vt, Chrom: "1", Stop: 100,
		ResLines: []string{"R1"}, SusLines: []string{"S1"}, OutDir: dir, MinConcordance: 0.9}

	o := base
	o.SusLines = []string{"S9"}
	if _, _, err := GeneSpace(o); err == nil || !strings.Contains(err.Error(), "S9") {
		t.Errorf("unknown line: %v", err)
	}
	o = base
	o.Trait = "flowering"
	if _, _, err := GeneSpace(o); err == nil || !strings.Contains(err.Error(), "disease-resistance") {
		t.Errorf("unknown trait: %v", err)
	}
	// No PRG or description file is fine.
	if _, _, err := GeneSpace(base); err != nil {
		t.Errorf("optional inputs: %v", err)
	}
}

func TestImpactScoreSequenceOntology(t *testing.T) {
	cases := []struct {
		impact, effect string
		upstream       bool
		want           int
	}{
		// Standard SnpEff INFO/ANN Sequence Ontology terms
		{"LOW", "synonymous_variant", false, 0},
		{"LOW", "start_retained_variant", false, 0},
		{"LOW", "stop_retained_variant", false, 0},
		{"LOW", "synonymous_variant&stop_retained_variant", false, 0},
		{"LOW", "synonymous_variant&splice_region_variant", false, 2},
		{"LOW", "splice_region_variant&intron_variant", false, 2},
		{"HIGH", "stop_gained", false, 4},
		{"HIGH", "frameshift_variant", false, 4},
		{"HIGH", "splice_acceptor_variant&intron_variant", false, 4},
		{"MODERATE", "missense_variant", false, 3},
		{"MODERATE", "missense_variant&splice_region_variant", false, 3},
		{"MODERATE", "disruptive_inframe_deletion", false, 3},
		{"MODIFIER", "5_prime_UTR_variant", false, 2},
		{"MODIFIER", "3_prime_UTR_variant", false, 2},
		{"MODIFIER", "upstream_gene_variant", false, 1},
		{"MODIFIER", "downstream_gene_variant", false, 0},
		{"MODIFIER", "intron_variant", false, 0},
		{"MODIFIER", "intergenic_region", false, 0},
		// Without impact column: derived purely from SO / compound effect terms
		{"", "frameshift_variant&stop_gained", false, 4},
		{"", "missense_variant&splice_region_variant", false, 3},
		{"", "5_prime_UTR_premature_start_codon_gain_variant", false, 2},
		{"", "upstream_gene_variant", false, 1},
		// Promoter-window cap still overrides body impact
		{"HIGH", "stop_gained", true, 1},
	}
	for _, c := range cases {
		if got := impactScore(c.impact, c.effect, c.upstream); got != c.want {
			t.Errorf("impactScore(%q, %q, %v) = %d, want %d", c.impact, c.effect, c.upstream, got, c.want)
		}
	}
}

func TestOverlappingGeneAttribution(t *testing.T) {
	dir := t.TempDir()
	// geneA and geneB overlap on Chr1 (1000-2000 and 1200-2500).
	// Variant at 1500 is stop_gained annotated specifically to geneA (Name=RPP_A).
	// geneB must NOT receive geneA's HIGH impact score or Tier A.
	gff := write(t, dir, "a.gff3", strings.Join([]string{
		"Chr1\t.\tgene\t1000\t2000\t.\t+\t.\tID=gene:geneA;Name=RPP_A",
		"Chr1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=transcript:geneA.1;Parent=gene:geneA",
		"Chr1\t.\tgene\t1200\t2500\t.\t-\t.\tID=gene:geneB;Name=NLR_B",
		"Chr1\t.\tmRNA\t1200\t2500\t.\t-\t.\tID=transcript:geneB.1;Parent=gene:geneB",
	}, "\n"))
	vt := write(t, dir, "v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tR1.GT\tR2.GT\tS1.GT\tS2.GT\tSNPEFF_ALLELE\tSNPEFF_EFFECT\tSNPEff_IMPACT\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID",
		"Chr1\t1500\tC\tT\tT/T\tT/T\tC/C\tC/C\tT\tstop_gained\tHIGH\tRPP_A\tgeneA.1",
	}, "\n"))
	desc := write(t, dir, "d.tsv", strings.Join([]string{
		"gene:geneA\tdisease resistance protein RPP13",
		"gene:geneB\tdisease resistance protein RPP13",
	}, "\n"))

	rows, _, err := GeneSpace(Options{
		GFF: gff, VariantTable: vt, Chrom: "Chr1", Start: 0, Stop: 5000,
		ResLines: []string{"R1", "R2"}, SusLines: []string{"S1", "S2"},
		DescFile: desc, OutDir: filepath.Join(dir, "out"),
		MinConcordance: 0.9, PromoterLength: 0,
	})
	if err != nil {
		t.Fatal(err)
	}
	byGene := map[string]GeneSpaceRow{}
	for _, r := range rows {
		byGene[r.Gene] = r
	}
	if byGene["gene:geneA"].VariantScore != 4 || byGene["gene:geneA"].Tier.Code != "A" {
		t.Errorf("geneA should get HIGH/Tier A via Name alias, got %+v", byGene["gene:geneA"])
	}
	if byGene["gene:geneB"].VariantScore != 0 || byGene["gene:geneB"].Tier.Code == "A" {
		t.Errorf("geneB must not inherit geneA's HIGH impact, got %+v", byGene["gene:geneB"])
	}
	if !strings.Contains(byGene["gene:geneB"].TopEffect, "other_gene") {
		t.Errorf("geneB TopEffect should indicate other_gene, got %q", byGene["gene:geneB"].TopEffect)
	}
}

func TestMultiallelicAlleleMismatch(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff3", strings.Join([]string{
		"Chr1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=g1.1;Parent=g1",
		"Chr1\t.\tmRNA\t3000\t4000\t.\t+\t.\tID=g2.1;Parent=g2",
		"Chr1\t.\tmRNA\t5000\t6000\t.\t+\t.\tID=g3.1;Parent=g3",
	}, "\n"))
	// g1: multiallelic A->G,T, SNPEFF_ALLELE=G (stop_gained), but R/S splits on T vs A (G absent) -> score 0
	// g2: multiallelic A->G,T, SNPEFF_ALLELE=G (stop_gained), R=A/A, S=G/G (ref resistant, S has stop_gained G) -> score 4
	// g3: numeric GT multiallelic A->G,T, SNPEFF_ALLELE=G, R=2/2 (T/T), S=0/0 (A/A) -> score 0
	vt := write(t, dir, "v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tR1.GT\tR2.GT\tS1.GT\tS2.GT\tSNPEFF_ALLELE\tSNPEFF_EFFECT\tSNPEff_IMPACT\tSNPEFF_GENE_NAME",
		"Chr1\t1500\tA\tG,T\tT/T\tT/T\tA/A\tA/A\tG\tstop_gained\tHIGH\tg1",
		"Chr1\t3500\tA\tG,T\tA/A\tA/A\tG/G\tG/G\tG\tstop_gained\tHIGH\tg2",
		"Chr1\t5500\tA\tG,T\t2/2\t2/2\t0/0\t0/0\tG\tstop_gained\tHIGH\tg3",
	}, "\n"))

	rows, _, err := GeneSpace(Options{
		GFF: gff, VariantTable: vt, Chrom: "Chr1", Start: 0, Stop: 7000,
		ResLines: []string{"R1", "R2"}, SusLines: []string{"S1", "S2"},
		OutDir: filepath.Join(dir, "out"), MinConcordance: 0.9, PromoterLength: 0,
	})
	if err != nil {
		t.Fatal(err)
	}
	byGene := map[string]GeneSpaceRow{}
	for _, r := range rows {
		byGene[r.Gene] = r
	}
	if byGene["g1"].VariantScore != 0 || !strings.Contains(byGene["g1"].TopEffect, "other_allele") {
		t.Errorf("g1 should reject non-annotated ALT allele T, got %+v", byGene["g1"])
	}
	if byGene["g2"].VariantScore != 4 {
		t.Errorf("g2 should accept reciprocal split where S carries stop_gained G, got %+v", byGene["g2"])
	}
	if byGene["g3"].VariantScore != 0 || !strings.Contains(byGene["g3"].TopEffect, "other_allele") {
		t.Errorf("g3 should reject numeric ALT index 2 when SNPEFF_ALLELE=G (index 1), got %+v", byGene["g3"])
	}
}

func TestBestConcordanceMatchesTopVariant(t *testing.T) {
	// Gene has an intronic variant with 1.0 concordance and a missense variant with 0.9 concordance.
	// BestConcordance must match the reported top concordant variant (missense: 0.9), not the intron (1.0).
	g := Gene{ID: "g1", Start: 1000, Stop: 2000, Strand: "+"}
	variants := []Variant{
		{
			POS: 1200, Effect: "intron_variant", Impact: "MODIFIER",
			ResGTs: []string{"1/1", "1/1", "1/1", "1/1", "1/1"},
			SusGTs: []string{"0/0", "0/0", "0/0", "0/0", "0/0"},
		},
		{
			POS: 1500, Effect: "missense_variant", Impact: "MODERATE",
			ResGTs: []string{"1/1", "1/1", "1/1", "1/1", "0/0"}, // 4/5 = 0.8
			SusGTs: []string{"0/0", "0/0", "0/0", "0/0", "0/0"}, // 5/5 = 1.0 -> mean 0.9
		},
	}
	prof, _ := GetProfile(DefaultProfile)
	row := scoreGene(g, variants, 0.9, 0, "", nil, prof, nil)
	if row.VariantScore != 3 || row.TopEffect != "missense_variant" {
		t.Fatalf("unexpected top variant: %+v", row)
	}
	if abs(row.BestConcordance-0.9) > 1e-9 {
		t.Errorf("BestConcordance = %v, want 0.9 (matching missense variant, not 1.0 intron)", row.BestConcordance)
	}
}

func TestSampleListDuplicatesAndOverlap(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff3", "1\t.\tmRNA\t1\t10\t.\t+\t.\tID=a.1;Parent=a\n")
	vt := write(t, dir, "v.tsv", "CHROM\tPOS\tR1.GT\tR2.GT\tS1.GT\n1\t5\t1/1\t1/1\t0/0\n")
	base := Options{
		GFF: gff, VariantTable: vt, Chrom: "1", Stop: 100,
		ResLines: []string{"R1", "R2"}, SusLines: []string{"S1"},
		OutDir: dir, MinConcordance: 0.9,
	}

	dupRes := base
	dupRes.ResLines = []string{"R1", "R1.GT"}
	if _, _, err := GeneSpace(dupRes); err == nil || !strings.Contains(err.Error(), "duplicate") {
		t.Errorf("expected duplicate error in --res-lines, got %v", err)
	}

	overlap := base
	overlap.ResLines = []string{"R1", "S1"}
	overlap.SusLines = []string{"S1"}
	if _, _, err := GeneSpace(overlap); err == nil || !strings.Contains(err.Error(), "both --res-lines and --sus-lines") {
		t.Errorf("expected overlap error between res and sus lines, got %v", err)
	}
}

func TestLoadGenesGzipAndGeneOnlyFeatures(t *testing.T) {
	dir := t.TempDir()
	content := strings.Join([]string{
		"##gff-version 3",
		"1\t.\tgene\t100\t400\t.\t+\t.\tID=g1;Name=RPP1",
		"1\t.\tmRNA\t120\t380\t.\t+\t.\tID=g1.1;Parent=g1",
		"1\t.\tgene\t500\t700\t.\t-\t.\tID=lnc1;Name=LNCRNA1",
	}, "\r\n") + "\r\n"

	gzPath := filepath.Join(dir, "genes.gff3.gz")
	f, err := os.Create(gzPath)
	if err != nil {
		t.Fatal(err)
	}
	gw := gzip.NewWriter(f)
	if _, err := gw.Write([]byte(content)); err != nil {
		t.Fatal(err)
	}
	if err := gw.Close(); err != nil {
		t.Fatal(err)
	}
	if err := f.Close(); err != nil {
		t.Fatal(err)
	}

	genes, err := loadGenes(gzPath, "1", 0, 1000)
	if err != nil {
		t.Fatal(err)
	}
	if len(genes) != 2 {
		t.Fatalf("expected both mRNA-backed g1 and gene-only lnc1, got %+v", genes)
	}
	if genes[0].ID != "g1" || genes[0].Start != 100 || genes[0].Stop != 400 || len(genes[0].Aliases) == 0 || genes[0].Aliases[0] != "RPP1" {
		t.Errorf("g1 bounds/aliases not merged from gene row: %+v", genes[0])
	}
	if genes[1].ID != "lnc1" || genes[1].Start != 500 || genes[1].Stop != 700 {
		t.Errorf("gene-only feature lnc1 dropped or wrong: %+v", genes[1])
	}
}

func TestGeneDescMapAndPrgMapHardened(t *testing.T) {
	dir := t.TempDir()
	descPath := write(t, dir, "desc.tsv", strings.Join([]string{
		"# comment line",
		"GeneID\tDescription",
		"g1\tNBS-LRR protein\tdisease resistance domain",
		"g1\tCC-NBS-LRR",
		"g1\tCC-NBS-LRR",
	}, "\r\n")+"\r\n")

	descs, err := geneDescMap(descPath)
	if err != nil {
		t.Fatal(err)
	}
	if _, hasHdr := descs["GeneID"]; hasHdr {
		t.Errorf("header row should have been skipped: %+v", descs)
	}
	wantDesc := "NBS-LRR protein; disease resistance domain; CC-NBS-LRR"
	if descs["g1"] != wantDesc {
		t.Errorf("geneDescMap[g1] = %q, want %q", descs["g1"], wantDesc)
	}

	prgPath := write(t, dir, "prg.tsv", strings.Join([]string{
		"QseqID\tQlen\tSseqID\tSlen\tPercIdent\tLength\tEval\tBitscore",
		"g1.1\t900\thit1\t900\t65\t800\t0\t950",
		"g1.1\t900\thit2\t900\t88\t890\t0\t1650",
		"g1.1\t900\thit3\t900\t70\t850\t0\t1200",
	}, "\r\n")+"\r\n")

	prgs, err := genePrgMap(prgPath)
	if err != nil {
		t.Fatal(err)
	}
	if prgs["g1.1"].Bitscore != 1650 || prgs["g1.1"].PercIdent != 88 {
		t.Errorf("Eval==0 tie should pick highest Bitscore (1650), got %+v", prgs["g1.1"])
	}
}

func TestProfileUpgradesAndFalsePositiveVetoes(t *testing.T) {
	p, err := GetProfile(DefaultProfile)
	if err != nil {
		t.Fatal(err)
	}
	cases := []struct {
		desc             string
		strong, weak, tf bool
	}{
		// False-positive vetoes
		{"DELLA protein RGA", false, false, false},
		{"heterotrimeric G-protein alpha subunit RGA1", false, false, false},
		{"DNA repair protein NBS1 (Nijmegen breakage syndrome)", false, false, false},
		{"proline-rich protein PR1", false, false, false},
		{"26S proteasome regulatory subunit PR2", false, false, false},
		{"ribosomal-like protein RLP1", false, false, false},
		{"LRR receptor-like serine/threonine-protein kinase BRI1", false, false, false},
		{"CLAVATA1 LRR receptor-like kinase", false, false, false},

		// Expanded R-gene & S-gene recall
		{"resistance gene analog RGA2", true, false, false},
		{"TMV resistance protein N-like", true, false, false},
		{"wheat tandem kinase WTK1", true, false, false},
		{"eukaryotic translation initiation factor 4G", true, false, false},
		{"powdery mildew resistant 4 (PMR4)", true, false, false},
		{"G-type lectin S-receptor-like serine/threonine-protein kinase", false, true, false},
		{"cysteine-rich receptor-like protein kinase 10", false, true, false},
		{"wall-associated kinase 2", false, true, false},

		// Pfam / InterPro domain ID recognition
		{"hypothetical protein; PF00931; PF00560", true, false, false},
		{"uncharacterized protein IPR000157", true, false, false},
		{"hypothetical protein; PF07714; PF13855", true, false, false},
		{"hypothetical protein; PF03094", true, false, false},
		{"uncharacterized protein PF01476 PF00069", true, false, false},
	}
	for _, c := range cases {
		s, w, f := matchTerms(p.Strong, c.desc), matchTerms(p.Weak, c.desc), matchTerms(p.TF, c.desc)
		if (len(s) > 0) != c.strong || (len(w) > 0) != c.weak || (len(f) > 0) != c.tf {
			t.Errorf("%q: got strong=%v weak=%v tf=%v, want (%v,%v,%v)",
				c.desc, s, w, f, c.strong, c.weak, c.tf)
		}
	}
}

func TestPrgSubjectCoverageAndMinLength(t *testing.T) {
	dir := t.TempDir()
	prgPath := write(t, dir, "prg.tsv", strings.Join([]string{
		"QseqID\tQlen\tSseqID\tSlen\tPercIdent\tLength\tEval\tBitscore",
		// Short 120aa fragment (100% query cov, 12% subj cov, len < 150) -> must fail Pass()
		"frag.1\t120\tPRG1\t1000\t90\t120\t1e-60\t220",
		// Partial LRR-only cross-hit (83% query cov, 22.7% subj cov) -> must fail Pass()
		"lrr_only.1\t300\tPRG2\t1100\t55\t250\t1e-40\t190",
		// Full-length NLR hit (88.9% query cov, 84.2% subj cov, len 800) -> passes
		"nlr.1\t900\tPRG3\t950\t62\t800\t1e-120\t900",
		// Same query has a lower-E fragment hit AND a passing full-length hit -> passing hit wins
		"iso.1\t900\tPRG4\t2000\t95\t140\t1e-80\t260",
		"iso.1\t900\tPRG5\t950\t60\t750\t1e-50\t600",
	}, "\n"))

	prgs, err := genePrgMap(prgPath)
	if err != nil {
		t.Fatal(err)
	}
	if prgs["frag.1"].Pass() {
		t.Errorf("short fragment hit should not pass: %+v", prgs["frag.1"])
	}
	if functionScore(ptr(prgs["frag.1"]), nil, nil, nil) != 1 {
		t.Errorf("fragment hit should earn weak FunctionScore=1")
	}
	if prgs["lrr_only.1"].Pass() {
		t.Errorf("low subject-coverage hit should not pass: %+v", prgs["lrr_only.1"])
	}
	if !prgs["nlr.1"].Pass() {
		t.Errorf("full-length NLR hit should pass: %+v", prgs["nlr.1"])
	}
	if !prgs["iso.1"].Pass() || prgs["iso.1"].Length != 750 {
		t.Errorf("passing full-length hit should beat lower-Eval non-passing fragment: %+v", prgs["iso.1"])
	}
}

func ptr(h PrgHit) *PrgHit { return &h }

func TestClassifyGT(t *testing.T) {
	cases := []struct {
		gt, ref, want string
	}{
		{"A/A", "A", "REF"},
		{"0/0", "A", "REF"},
		{"0|0", "A", "REF"},
		{"A/G", "A", "HET"},
		{"0/1", "A", "HET"},
		{"1|0", "A", "HET"},
		{"G/G", "A", "ALT"},
		{"1/1", "A", "ALT"},
		{"ATG/A", "ATG", "HET"},
		{"A/A", "ATG", "ALT"},
		{"./.", "A", "MISS"},
		{".", "A", "MISS"},
		{"", "A", "MISS"},
	}
	for _, c := range cases {
		if got := classifyGT(c.gt, c.ref); got != c.want {
			t.Errorf("classifyGT(%q, %q) = %q, want %q", c.gt, c.ref, got, c.want)
		}
	}
}

func TestTopVariantFieldsVariantsSheetAndTSV(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff3", strings.Join([]string{
		"Chr04\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=nlr.1;Parent=nlr",
		"Chr04\t.\tmRNA\t5000\t6000\t.\t+\t.\tID=prom.1;Parent=prom",
		"Chr04\t.\tmRNA\t8000\t9000\t.\t+\t.\tID=quiet.1;Parent=quiet",
	}, "\n"))
	vt := write(t, dir, "v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tR1.GT\tR2.GT\tS1.GT\tS2.GT\tSNPEFF_ALLELE\tSNPEFF_EFFECT\tSNPEff_IMPACT\tSNPEFF_AMINO_ACID_CHANGE\tSNPEFF_GENE_NAME",
		"Chr04\t1200\tA\tG\tG/G\tG/G\tA/A\tA/A\tG\tintron_variant\tMODIFIER\tNA\tnlr",
		"Chr04\t1500\tC\tT\tT/T\tC/T\tC/C\tC/C\tT\tmissense_variant\tMODERATE\tp.Arg312Cys\tnlr",
		// Upstream promoter variant for prom (must NOT carry AA change onto prom)
		"Chr04\t4500\tG\tA\t1/1\t1/1\t0/0\t0/0\tA\tstop_gained\tHIGH\tp.Gln10*\tother",
	}, "\n"))
	desc := write(t, dir, "d.tsv", "nlr\tdisease resistance protein RPP13\n")

	rows, xlsxPath, err := GeneSpace(Options{
		GFF: gff, VariantTable: vt, Chrom: "Chr04", Start: 0, Stop: 10000,
		ResLines: []string{"R1", "R2"}, SusLines: []string{"S1", "S2"},
		DescFile: desc, OutDir: filepath.Join(dir, "out"),
		MinConcordance: 0.9, PromoterLength: 2000,
	})
	if err != nil {
		t.Fatal(err)
	}

	byGene := map[string]GeneSpaceRow{}
	for _, r := range rows {
		byGene[r.Gene] = r
	}
	nlr := byGene["nlr"]
	if nlr.Chrom != "Chr04" || nlr.TopPos != 1500 || nlr.TopAllele != "T" || nlr.TopAAChange != "p.Arg312Cys" {
		t.Errorf("nlr top variant fields wrong: %+v", nlr)
	}
	if len(nlr.ConcordantVariants) != 2 || nlr.ConcordantVariants[0].POS != 1500 || nlr.ConcordantVariants[1].POS != 1200 {
		t.Errorf("nlr concordant variants should be ordered missense (1500) then intron (1200), got %+v", nlr.ConcordantVariants)
	}
	prom := byGene["prom"]
	// Numeric 1/1 on G->A resolves to nucleotide allele "A"; upstream must not inherit other gene's AA change.
	if prom.TopPos != 4500 || prom.TopAllele != "A" || prom.TopAAChange != "" {
		t.Errorf("prom top variant fields wrong: %+v", prom)
	}
	quiet := byGene["quiet"]
	if quiet.TopPos != 0 || quiet.TopAllele != "" || quiet.TopAAChange != "" {
		t.Errorf("quiet should have empty top variant fields: %+v", quiet)
	}

	// Verify Excel workbook sheets: GeneSpace, Concordant Variants, Legend.
	f, err := excelize.OpenFile(xlsxPath)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()

	gsRows, err := f.GetRows("GeneSpace")
	if err != nil {
		t.Fatal(err)
	}
	hdrIdx := map[string]int{}
	for i, h := range gsRows[0] {
		hdrIdx[h] = i
	}
	for _, wantCol := range []string{"Chrom", "Start", "Stop", "Top variant POS", "Resistant allele", "AA change"} {
		if _, ok := hdrIdx[wantCol]; !ok {
			t.Fatalf("GeneSpace sheet missing column %q (got %v)", wantCol, gsRows[0])
		}
	}
	// Row 1 is nlr (Tier A).
	if gsRows[1][hdrIdx["Gene"]] != "nlr" ||
		gsRows[1][hdrIdx["Chrom"]] != "Chr04" ||
		gsRows[1][hdrIdx["Top variant POS"]] != "1500" ||
		gsRows[1][hdrIdx["Resistant allele"]] != "T" ||
		gsRows[1][hdrIdx["AA change"]] != "p.Arg312Cys" {
		t.Errorf("unexpected nlr Excel row: %v", gsRows[1])
	}

	varRows, err := f.GetRows("Concordant Variants")
	if err != nil {
		t.Fatalf("Concordant Variants sheet missing: %v", err)
	}
	// Header + 2 nlr variants + 1 prom variant = 4 rows.
	if len(varRows) != 4 {
		t.Fatalf("Concordant Variants rows = %d, want 4 (%v)", len(varRows), varRows)
	}
	wantVarTail := []string{"R1.GT", "R2.GT", "S1.GT", "S2.GT"}
	gotTail := varRows[0][len(varRows[0])-4:]
	for i := range wantVarTail {
		if gotTail[i] != wantVarTail[i] {
			t.Errorf("Concordant Variants GT header tail = %v, want %v", gotTail, wantVarTail)
			break
		}
	}
	if varRows[1][0] != "nlr" || varRows[1][3] != "1500" || varRows[1][11] != "p.Arg312Cys" || varRows[1][13] != "T/T" {
		t.Errorf("unexpected first Concordant Variants row: %v", varRows[1])
	}

	// Verify companion TSV exists and matches GeneSpace sheet.
	tsvPath := strings.TrimSuffix(xlsxPath, ".xlsx") + ".tsv"
	rawTSV, err := os.ReadFile(tsvPath)
	if err != nil {
		t.Fatalf("companion TSV missing at %s: %v", tsvPath, err)
	}
	tsvLines := strings.Split(strings.TrimSpace(string(rawTSV)), "\n")
	if len(tsvLines) != 4 {
		t.Fatalf("TSV lines = %d, want 4", len(tsvLines))
	}
	tsvRow1 := strings.Split(tsvLines[1], "\t")
	if tsvRow1[hdrIdx["Gene"]] != "nlr" || tsvRow1[hdrIdx["Top variant POS"]] != "1500" ||
		tsvRow1[hdrIdx["Resistant allele"]] != "T" || tsvRow1[hdrIdx["AA change"]] != "p.Arg312Cys" {
		t.Errorf("unexpected TSV row 1: %v", tsvRow1)
	}
}

// Pooled bulks are 0/1 at any allele frequency, so genotype concordance cannot
// see the split; a VariantTester scoring read counts can.
func TestScoreGeneWithTester(t *testing.T) {
	g := Gene{ID: "g1", Start: 1000, Stop: 2000, Strand: "+"}
	variants := []Variant{{
		POS: 1500, REF: "A", ALT: "G", Effect: "missense_variant", Impact: "MODERATE",
		ResGTs: []string{"0/1"}, SusGTs: []string{"0/1"},
	}}
	prof, _ := GetProfile(DefaultProfile)

	if row := scoreGene(g, variants, 0.9, 0, "", nil, prof, nil); row.NumConcordant != 0 {
		t.Fatalf("genotype concordance should not split two 0/1 bulks: %+v", row)
	}

	split := func(Variant) SNPTest {
		return SNPTest{Concordance: 0.95, Mode: "AF", Allele: "1", SusAllele: "0", Testable: true}
	}
	row := scoreGene(g, variants, 0.9, 0, "", nil, prof, split)
	if row.NumConcordant != 1 || row.VariantScore != 3 || row.TopAllele != "G" || row.BestMode != "AF" {
		t.Fatalf("tester split not used: %+v", row)
	}
	if abs(row.BestConcordance-0.95) > 1e-9 {
		t.Errorf("BestConcordance = %v, want 0.95", row.BestConcordance)
	}

	for name, test := range map[string]func(Variant) SNPTest{
		"untestable": func(Variant) SNPTest { return SNPTest{Concordance: 1, Testable: false} },
		"below min":  func(Variant) SNPTest { return SNPTest{Concordance: 0.5, Allele: "1", Testable: true} },
	} {
		if row := scoreGene(g, variants, 0.9, 0, "", nil, prof, test); row.NumConcordant != 0 {
			t.Errorf("%s: want no concordant variant, got %+v", name, row)
		}
	}
}

// On a multiallelic row the annotated effect counts only when SNPEFF_ALLELE is
// the allele the tester says marks R or S.
func TestScoreGeneTesterMultiallelic(t *testing.T) {
	g := Gene{ID: "g1", Start: 1000, Stop: 2000, Strand: "+"}
	variants := []Variant{{
		POS: 1500, REF: "A", ALT: "C,G", AnnAllele: "G", Effect: "stop_gained", Impact: "HIGH",
		ResGTs: []string{"0/2"}, SusGTs: []string{"0/1"},
	}}
	prof, _ := GetProfile(DefaultProfile)
	for _, tc := range []struct {
		name          string
		allele, sus   string
		wantScore     int
		wantEffectHas string
	}{
		{"resistant allele annotated", "2", "0", 4, "stop_gained"},
		{"susceptible allele annotated", "0", "2", 4, "stop_gained"},
		{"other allele annotated", "1", "0", 0, "other_allele"},
		{"susceptible allele unknown", "1", "", 0, "other_allele"},
	} {
		test := func(Variant) SNPTest {
			return SNPTest{Concordance: 1, Allele: tc.allele, SusAllele: tc.sus, Testable: true}
		}
		row := scoreGene(g, variants, 0.9, 0, "", nil, prof, test)
		if row.NumConcordant != 1 || row.VariantScore != tc.wantScore || !strings.Contains(row.TopEffect, tc.wantEffectHas) {
			t.Errorf("%s: got score %d effect %q, want %d %q", tc.name, row.VariantScore, row.TopEffect, tc.wantScore, tc.wantEffectHas)
		}
	}
}

func TestGeneSpaceOptionsTester(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff", "1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=g.1;Parent=g\n")
	vt := write(t, dir, "v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tHB.GT\tLB.GT\tSNPEFF_EFFECT\tSNPEFF_IMPACT",
		"1\t1500\tA\tG\t0/1\t0/1\tmissense_variant\tMODERATE",
	}, "\n"))
	var calls []string
	rows, _, err := GeneSpace(Options{
		GFF: gff, VariantTable: vt, Chrom: "1", Start: 0, Stop: 5000,
		ResLines: []string{"HB"}, SusLines: []string{"LB"}, OutDir: filepath.Join(dir, "out"),
		MinConcordance: 0.9,
		Tester: func(chrom string, v Variant) SNPTest {
			calls = append(calls, chrom)
			return SNPTest{Concordance: 0.97, Mode: "AF", Allele: "1", Testable: true}
		},
	})
	if err != nil {
		t.Fatal(err)
	}
	if len(calls) != 1 || calls[0] != "1" {
		t.Fatalf("tester calls = %v, want one call on chrom 1", calls)
	}
	if len(rows) != 1 || rows[0].NumConcordant != 1 || rows[0].TopAllele != "G" {
		t.Fatalf("unexpected rows: %+v", rows)
	}
}

// A preloaded Reference ranks the same genes as reading the files per window,
// and only returns genes in the window.
func TestGeneSpaceReference(t *testing.T) {
	dir := t.TempDir()
	gff := write(t, dir, "a.gff", strings.Join([]string{
		"1\t.\tgene\t1000\t2000\t.\t+\t.\tID=g1",
		"1\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=g1.1;Parent=g1",
		"1\t.\tmRNA\t8000\t9000\t.\t-\t.\tID=g2.1;Parent=g2",
		"2\t.\tmRNA\t1000\t2000\t.\t+\t.\tID=g1.1;Parent=g1", // same ID, other chromosome
	}, "\n")+"\n")
	desc := write(t, dir, "d.tsv", "g1\tdisease resistance protein\n")
	vt := write(t, dir, "v.tsv", strings.Join([]string{
		"CHROM\tPOS\tREF\tALT\tHB.GT\tLB.GT\tSNPEFF_EFFECT\tSNPEFF_IMPACT",
		"1\t1500\tA\tG\t1/1\t0/0\tmissense_variant\tMODERATE",
		"2\t1500\tA\tG\t1/1\t0/0\tmissense_variant\tMODERATE",
	}, "\n"))
	ref, err := LoadReference(gff, desc, "")
	if err != nil {
		t.Fatal(err)
	}
	for _, chrom := range []string{"1", "2"} {
		opts := Options{
			GFF: gff, DescFile: desc, VariantTable: vt, Chrom: chrom, Start: 0, Stop: 5000,
			ResLines: []string{"HB"}, SusLines: []string{"LB"}, OutDir: filepath.Join(dir, "files"), MinConcordance: 0.9,
		}
		want, _, err := GeneSpace(opts)
		if err != nil {
			t.Fatal(err)
		}
		opts.GFF, opts.DescFile, opts.Reference, opts.OutDir = "", "", ref, filepath.Join(dir, "ref")
		got, _, err := GeneSpace(opts)
		if err != nil {
			t.Fatal(err)
		}
		if !reflect.DeepEqual(got, want) || len(got) != 1 || got[0].Gene != "g1" {
			t.Errorf("chrom %s: Reference rows %+v, file rows %+v", chrom, got, want)
		}
	}
	if _, err := LoadReference("", "", ""); err == nil {
		t.Error("LoadReference without a GFF: expected an error")
	}
	if _, err := LoadReference(filepath.Join(dir, "missing.gff"), "", ""); err == nil {
		t.Error("LoadReference with a missing GFF: expected an error")
	}
}
