package annotation

import (
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"
	"time"

	"github.com/gmaffy/genome-whisperer/warehouse"
)

// CreateSuperVcfWithInputs writes a plain and a BSA-seq super VCF for every
// input, from a single snpEff run, and reuses both when nothing changed.
func TestCreateSuperVcfWritesPlainAndBsaseqTables(t *testing.T) {
	countFile := installFakeSnpEff(t)
	dir := t.TempDir()
	vcf := filepath.Join(dir, "cohort.vcf")
	body := "##fileformat=VCFv4.2\n" +
		`##INFO=<ID=ANN,Number=.,Type=String,Description="snpEff">` + "\n" +
		`##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">` + "\n" +
		`##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">` + "\n" +
		`##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">` + "\n" +
		`##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">` + "\n" +
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR1\tS1\n" +
		"chr1\t100\t.\tA\tG\t50\tPASS\tANN=G|synonymous_variant|LOW|G1|G1|transcript|T1|protein_coding|1/5|c.3A>G|p.Ala1Ala|3/300|3/300|1/100||\tGT:AD:DP:GQ\t0/1:5,6:11:40\t1/1:0,9:9:27\n" +
		"chr1\t200\t.\tC\tT\t60\tPASS\tANN=T|missense_variant|MODERATE|G2|G2|transcript|T2|protein_coding|2/5|c.10C>T|p.Arg4Cys|10/300|10/300|4/100||\tGT:AD:DP:GQ\t0/0:12,0:12:36\t0/1:4,4:8:20\n"
	if err := os.WriteFile(vcf, []byte(body), 0644); err != nil {
		t.Fatal(err)
	}
	cfg := filepath.Join(dir, "snpEff.config")
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\n"), 0644); err != nil {
		t.Fatal(err)
	}
	inputs := &SuperVcfInputs{DB: "db", SnpEffDir: dir, ConfigPath: cfg}

	// opts.BSAseq is ignored: both tables are always written.
	out, err := CreateSuperVcfWithInputs([]string{vcf}, SnpEffOptions{BSAseq: true}, inputs)
	if err != nil {
		t.Fatal(err)
	}
	plain := filepath.Join(dir, "cohort.snpEff_EFF_SUPER_VCF.tsv")
	bsa := filepath.Join(dir, "cohort.bsaseq.snpEff_EFF_SUPER_VCF.tsv")
	if !slices.Equal(out, []string{plain, bsa}) {
		t.Fatalf("outputs = %v, want [%s %s]", out, plain, bsa)
	}
	for _, p := range out {
		if !strings.HasSuffix(p, warehouse.SuffixSuperTsv) {
			t.Errorf("%s must keep the warehouse suffix %s", p, warehouse.SuffixSuperTsv)
		}
	}
	if n := fakeRuns(t, countFile); n != 1 {
		t.Fatalf("snpEff must run once for both tables, ran %d times", n)
	}

	plainRows := readTable(t, plain)
	bsaRows := readTable(t, bsa)
	for _, col := range []string{"R1.AD", "R1.DP", "R1.GQ", "S1.AD", "S1.DP", "S1.GQ"} {
		if slices.Contains(plainRows[0], col) {
			t.Errorf("plain table must not have %s", col)
		}
		if !slices.Contains(bsaRows[0], col) {
			t.Errorf("BSA-seq table is missing %s; header %v", col, bsaRows[0])
		}
	}
	if i := slices.Index(bsaRows[0], "R1.AD"); i < 0 || bsaRows[1][i] != "5,6" {
		t.Errorf("R1.AD of the first variant should be 5,6, row %v", bsaRows[1])
	}

	// Without its AD/DP/GQ columns the BSA-seq table is the plain table.
	if len(bsaRows) != len(plainRows) {
		t.Fatalf("row counts differ: plain %d, bsaseq %d", len(plainRows), len(bsaRows))
	}
	var keep []int
	for i, h := range bsaRows[0] {
		if !strings.HasSuffix(h, ".AD") && !strings.HasSuffix(h, ".DP") && !strings.HasSuffix(h, ".GQ") {
			keep = append(keep, i)
		}
	}
	for r := range bsaRows {
		var got []string
		for _, i := range keep {
			got = append(got, bsaRows[r][i])
		}
		if !slices.Equal(got, plainRows[r]) {
			t.Fatalf("row %d differs once AD/DP/GQ are dropped:\n bsaseq %v\n plain  %v", r, got, plainRows[r])
		}
	}

	// Unchanged inputs: both tables reused, snpEff not run again.
	first := mtimes(t, out)
	time.Sleep(20 * time.Millisecond)
	if _, err := CreateSuperVcfWithInputs([]string{vcf}, SnpEffOptions{}, inputs); err != nil {
		t.Fatal(err)
	}
	if !slices.Equal(mtimes(t, out), first) {
		t.Fatal("unchanged inputs must reuse both super VCF tables")
	}
	if n := fakeRuns(t, countFile); n != 1 {
		t.Fatalf("a reuse run must not invoke snpEff, ran %d times", n)
	}

	// A deleted BSA-seq super VCF is rebuilt without rerunning snpEff.
	if err := os.Remove(bsa); err != nil {
		t.Fatal(err)
	}
	if _, err := CreateSuperVcfWithInputs([]string{vcf}, SnpEffOptions{}, inputs); err != nil {
		t.Fatal(err)
	}
	if _, err := os.Stat(bsa); err != nil {
		t.Fatalf("deleted BSA-seq super VCF must be rebuilt: %v", err)
	}
	if n := fakeRuns(t, countFile); n != 1 {
		t.Fatalf("rebuilding the BSA-seq table must not invoke snpEff, ran %d times", n)
	}
}

func TestBsaseqTablePath(t *testing.T) {
	got := bsaseqTablePath("/d/SQ.v1.gatk_gatk.all.hard_filtered" + warehouse.SuffixEffTsv)
	want := "/d/SQ.v1.gatk_gatk.all.hard_filtered.bsaseq" + warehouse.SuffixEffTsv
	if got != want {
		t.Fatalf("bsaseqTablePath = %s, want %s", got, want)
	}
	if s := superVcfOutputName(got); s != "/d/SQ.v1.gatk_gatk.all.hard_filtered.bsaseq"+warehouse.SuffixSuperTsv {
		t.Fatalf("super VCF name = %s", s)
	}
}

func readTable(t *testing.T, path string) [][]string {
	t.Helper()
	b, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	var rows [][]string
	for _, line := range strings.Split(strings.TrimRight(string(b), "\n"), "\n") {
		rows = append(rows, strings.Split(line, "\t"))
	}
	return rows
}

func mtimes(t *testing.T, paths []string) []time.Time {
	t.Helper()
	var out []time.Time
	for _, p := range paths {
		info, err := os.Stat(p)
		if err != nil {
			t.Fatal(err)
		}
		out = append(out, info.ModTime())
	}
	return out
}
