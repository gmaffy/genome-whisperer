package utils

import (
	"bytes"
	"compress/gzip"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

const vttFixture = `##fileformat=VCFv4.2
##INFO=<ID=EFF,Number=.,Type=String,Description="snpEff">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
chr1	100	.	A	G	50.5	PASS	DP=10;EFF=MISSENSE(MODERATE|x)	GT:AD:DP:GQ	0/1:5,5:10:99	1|1:0,8:8:30
chr1	200	.	AT	A	.	.	DP=3	GT:AD:DP:GQ	./.:.:.:.	0/0:3,0:3:9
chr1	300	.	C	T,CA	20	PASS	EFF=X(Y)	GT	1/2	.
chr1	400	.	G	A	9	LowQual	EFF=Z(W)	GT	0/1	0/1
chr2	10	.	AC	GT	30	PASS	.	GT:GQ	0/1:20
chr2	20	.	A	<DEL>	30	PASS	.	GT	0/1	0/1
chr2	30	.	A	*,G	30	PASS	.	GT	1/2	0/2
`

func streamTable(t *testing.T, in string, opts VariantsToTableOptions) []string {
	t.Helper()
	var out bytes.Buffer
	if err := VariantsToTableStream(strings.NewReader(in), &out, opts); err != nil {
		t.Fatalf("VariantsToTableStream: %v", err)
	}
	return strings.Split(strings.TrimRight(out.String(), "\n"), "\n")
}

// The four contracts gatk VariantsToTable provided and downstream code relies
// on: base-decoded GT, synthesized TYPE, per-sample interleaving with NA for
// missing values, and PASS/. filtering.
func TestVariantsToTableStreamMatchesGatkContracts(t *testing.T) {
	got := streamTable(t, vttFixture, VariantsToTableOptions{})
	want := []string{
		"CHROM\tPOS\tREF\tALT\tQUAL\tTYPE\tEFF\tS1.GT\tS2.GT",
		"chr1\t100\tA\tG\t50.5\tSNP\tMISSENSE(MODERATE|x)\tA/G\tG|G",
		"chr1\t200\tAT\tA\tNA\tINDEL\tNA\t./.\tAT/AT",
		"chr1\t300\tC\tT,CA\t20\tMIXED\tX(Y)\tT/CA\t./.",
		// chr1:400 is LowQual and must be dropped.
		"chr2\t10\tAC\tGT\t30\tMNP\tNA\tAC/GT\t./.",
		"chr2\t20\tA\t<DEL>\t30\tSYMBOLIC\tNA\tA/<DEL>\tA/<DEL>",
		"chr2\t30\tA\t*,G\t30\tMIXED\tNA\t*/G\tA/G",
	}
	assertLines(t, got, want)
}

func TestVariantsToTableStreamBSAseqColumns(t *testing.T) {
	got := streamTable(t, vttFixture, VariantsToTableOptions{BSAseq: true, EFFMode: EFFNever})
	want := []string{
		"CHROM\tPOS\tREF\tALT\tQUAL\tTYPE\tS1.GT\tS1.AD\tS1.DP\tS1.GQ\tS2.GT\tS2.AD\tS2.DP\tS2.GQ",
		"chr1\t100\tA\tG\t50.5\tSNP\tA/G\t5,5\t10\t99\tG|G\t0,8\t8\t30",
		"chr1\t200\tAT\tA\tNA\tINDEL\t./.\tNA\tNA\tNA\tAT/AT\t3,0\t3\t9",
	}
	assertLines(t, got[:3], want)
}

func TestVariantsToTableStreamIncludeFiltered(t *testing.T) {
	got := streamTable(t, vttFixture, VariantsToTableOptions{IncludeFiltered: true, EFFMode: EFFNever})
	found := false
	for _, l := range got {
		if strings.HasPrefix(l, "chr1\t400\t") {
			found = true
		}
	}
	if !found {
		t.Fatalf("IncludeFiltered should keep chr1:400, got:\n%s", strings.Join(got, "\n"))
	}
}

// EFFExpand must drop the raw EFF column and append the expanded columns after
// every sample column, which is the layout splitEffColumns has always produced.
func TestVariantsToTableStreamEFFExpandAppendsAfterSamples(t *testing.T) {
	var seen []string
	got := streamTable(t, vttFixture, VariantsToTableOptions{
		EFFMode: EFFNever, // ignored when EFFExpand is set
		EFFExpand: func(dst, eff []byte) []byte {
			seen = append(seen, string(eff))
			dst = append(append(dst, "E:"...), eff...)
			return append(dst, "\tz"...)
		},
		EFFExpandHeader: []string{"A", "B"},
	})
	if got[0] != "CHROM\tPOS\tREF\tALT\tQUAL\tTYPE\tS1.GT\tS2.GT\tA\tB" {
		t.Fatalf("header = %q", got[0])
	}
	if got[1] != "chr1\t100\tA\tG\t50.5\tSNP\tA/G\tG|G\tE:MISSENSE(MODERATE|x)\tz" {
		t.Fatalf("row 1 = %q", got[1])
	}
	if got[2] != "chr1\t200\tAT\tA\tNA\tINDEL\t./.\tAT/AT\tE:NA\tz" {
		t.Fatalf("missing EFF must be passed to EFFExpand as NA, row 2 = %q", got[2])
	}
	if len(seen) != 6 {
		t.Fatalf("EFFExpand called %d times, want 6 (one per PASS record)", len(seen))
	}
}

func TestVariantsToTableStreamEFFExpandNeedsHeader(t *testing.T) {
	err := VariantsToTableStream(strings.NewReader(vttFixture), io.Discard, VariantsToTableOptions{
		EFFExpand: func(dst, _ []byte) []byte { return dst },
	})
	if err == nil {
		t.Fatal("expected error when EFFExpand has no header")
	}
}

func TestStreamVCFToBGZFAndTableCommitAndAbort(t *testing.T) {
	dir := t.TempDir()
	vcfGz := filepath.Join(dir, "x.snpEff.vcf.gz")
	tsv := filepath.Join(dir, "x.snpEff_EFF.tsv")

	commit, _, err := StreamVCFToBGZFAndTable(strings.NewReader(vttFixture), vcfGz, tsv, VariantsToTableOptions{})
	if err != nil {
		t.Fatal(err)
	}
	for _, p := range []string{vcfGz, tsv} {
		if _, err := os.Stat(p); err == nil {
			t.Fatalf("%s must not exist before commit", p)
		}
	}
	if err := commit(false, false); err != nil {
		t.Fatal(err)
	}

	f, err := os.Open(vcfGz)
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	gz, err := gzip.NewReader(f)
	if err != nil {
		t.Fatal(err)
	}
	body, err := io.ReadAll(gz)
	if err != nil {
		t.Fatal(err)
	}
	if string(body) != vttFixture {
		t.Fatalf("bgzipped VCF does not round-trip the input")
	}
	if b, _ := os.ReadFile(tsv); !strings.HasPrefix(string(b), "CHROM\tPOS") {
		t.Fatalf("table not committed: %q", b)
	}

	// abort leaves no outputs or temporaries behind.
	vcfGz2 := filepath.Join(dir, "y.snpEff.vcf.gz")
	tsv2 := filepath.Join(dir, "y.tsv")
	_, abort2, err := StreamVCFToBGZFAndTable(strings.NewReader(vttFixture), vcfGz2, tsv2, VariantsToTableOptions{})
	if err != nil {
		t.Fatal(err)
	}
	abort2()
	entries, _ := os.ReadDir(dir)
	for _, e := range entries {
		if strings.HasPrefix(e.Name(), "y.") {
			t.Fatalf("abort left %s behind", e.Name())
		}
	}
}

func TestStreamVCFToBGZFAndTableBuildsInMemoryTBIWithoutExternalTools(t *testing.T) {
	// Empty PATH proves commit(true, false) writes .tbi purely in-memory
	// without spawning bcftools or tabix.
	t.Setenv("PATH", "")

	dir := t.TempDir()
	vcfGz := filepath.Join(dir, "inmem.snpEff.vcf.gz")
	tsv := filepath.Join(dir, "inmem.snpEff_EFF.tsv")

	commit, _, err := StreamVCFToBGZFAndTable(strings.NewReader(vttFixture), vcfGz, tsv, VariantsToTableOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if err := commit(true, false); err != nil {
		t.Fatalf("in-memory TBI commit failed: %v", err)
	}

	tbiFile, err := os.Open(vcfGz + ".tbi")
	if err != nil {
		t.Fatalf("expected .tbi written beside %s: %v", vcfGz, err)
	}
	defer tbiFile.Close()
	gz, err := gzip.NewReader(tbiFile)
	if err != nil {
		t.Fatalf("opening .tbi gzip: %v", err)
	}
	defer gz.Close()
	magic := make([]byte, 4)
	if _, err := io.ReadFull(gz, magic); err != nil {
		t.Fatalf("reading .tbi magic: %v", err)
	}
	if string(magic) != "TBI\x01" {
		t.Fatalf("unexpected .tbi magic %q, want TBI\\x01", magic)
	}

	// Unsorted input cannot use in-memory TBI and with empty PATH must return an
	// indexing error rather than silently succeeding without an index.
	unsorted := "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
		"chr1\t200\t.\tA\tG\t30\tPASS\t.\tGT\t0/1\n" +
		"chr1\t100\t.\tA\tG\t30\tPASS\t.\tGT\t0/1\n"
	vcfGzBad := filepath.Join(dir, "unsorted.snpEff.vcf.gz")
	tsvBad := filepath.Join(dir, "unsorted.snpEff_EFF.tsv")
	commitBad, _, err := StreamVCFToBGZFAndTable(strings.NewReader(unsorted), vcfGzBad, tsvBad, VariantsToTableOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if err := commitBad(true, false); err == nil {
		t.Fatal("expected error when indexing fails and no external indexer is on PATH")
	}
	if _, err := os.Stat(vcfGzBad); err == nil {
		t.Fatal("failed index commit must not leave final VCF in place")
	}
}

func TestVariantsToTableStreamAnnExpandAndOmitHeader(t *testing.T) {
	in := "##fileformat=VCFv4.2\n" +
		`##INFO=<ID=ANN,Number=.,Type=String,Description="ANN">` + "\n" +
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
		"chr1\t100\t.\tA\t*,G\t50\tPASS\tANN=G|missense_variant|MODERATE\tGT\t1/2\n"

	got := streamTable(t, in, VariantsToTableOptions{
		OmitHeader: true,
		AnnExpand: func(dst, ann, eff []byte, alts [][]byte) []byte {
			dst = append(dst, ann...)
			dst = append(dst, '\t')
			dst = append(dst, bytes.Join(alts, []byte("+"))...)
			return dst
		},
		AnnExpandHeader: []string{"ANN_RAW", "ALTS"},
	})
	if len(got) != 1 {
		t.Fatalf("expected 1 row with OmitHeader=true, got %d: %v", len(got), got)
	}
	want := "chr1\t100\tA\t*,G\t50\tMIXED\t*/G\tG|missense_variant|MODERATE\t*+G"
	if got[0] != want {
		t.Fatalf("row = %q, want %q", got[0], want)
	}
}

func assertLines(t *testing.T, got, want []string) {
	t.Helper()
	if len(got) != len(want) {
		t.Fatalf("got %d lines, want %d:\n%s", len(got), len(want), strings.Join(got, "\n"))
	}
	for i := range want {
		if got[i] != want[i] {
			t.Errorf("line %d:\n got  %q\n want %q", i, got[i], want[i])
		}
	}
}
