package annotation

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/gmaffy/genome-whisperer/warehouse"
)

// EFF values below follow `snpEff -o gatk` output (EFF format version 2, see
// VcfEffect.createEffField in snpEff): nine fixed fields ending in Exon_Rank,
// then an optional errors/warnings field whose codes are joined by '+'.
func TestAppendSplitEFFGatkLayout(t *testing.T) {
	cases := []struct {
		name, eff string
		want      []string
	}{
		{
			name: "coding with exon rank",
			eff:  "NON_SYNONYMOUS_CODING(MODERATE|MISSENSE|Gcc/Acc|A12T|GENE1|protein_coding|CODING|TX1.1|2)",
			want: []string{"NON_SYNONYMOUS_CODING", "MODERATE", "MISSENSE", "Gcc/Acc", "A12T", "GENE1", "protein_coding", "CODING", "TX1.1", "2", "", ""},
		},
		{
			name: "intergenic: empty gene fields, no rank",
			eff:  "INTERGENIC(MODIFIER|||||||||)",
			want: []string{"INTERGENIC", "MODIFIER", "", "", "", "", "", "", "", "", "", ""},
		},
		{
			name: "upstream with distance in codon field",
			eff:  "UPSTREAM(MODIFIER||1234||GENE2|protein_coding|CODING|TX2|)",
			want: []string{"UPSTREAM", "MODIFIER", "", "1234", "", "GENE2", "protein_coding", "CODING", "TX2", "", "", ""},
		},
		{
			name: "warning only goes to WARNINGS, not ERRORS",
			eff:  "STOP_GAINED(HIGH|NONSENSE|Cag/Tag|Q5*|G3|protein_coding|CODING|T3|1|WARNING_TRANSCRIPT_NO_START_CODON)",
			want: []string{"STOP_GAINED", "HIGH", "NONSENSE", "Cag/Tag", "Q5*", "G3", "protein_coding", "CODING", "T3", "1", "", "WARNING_TRANSCRIPT_NO_START_CODON"},
		},
		{
			name: "errors and warnings joined by + are separated",
			eff:  "EXON(MODIFIER||||G4|protein_coding|CODING|T4|3|ERROR_OUT_OF_CHROMOSOME_RANGE+WARNING_REF_DOES_NOT_MATCH_GENOME+WARNING_TRANSCRIPT_INCOMPLETE)",
			want: []string{"EXON", "MODIFIER", "", "", "", "G4", "protein_coding", "CODING", "T4", "3", "ERROR_OUT_OF_CHROMOSOME_RANGE", "WARNING_REF_DOES_NOT_MATCH_GENOME+WARNING_TRANSCRIPT_INCOMPLETE"},
		},
		{
			name: "only the first of several effects is read",
			eff:  "SYN(LOW|SILENT|x|y|G1|protein_coding|CODING|T1|1),MIS(MODERATE|MISSENSE|a|b|G2|protein_coding|CODING|T2|2)",
			want: []string{"SYN", "LOW", "SILENT", "x", "y", "G1", "protein_coding", "CODING", "T1", "1", "", ""},
		},
		{
			name: "surrounding whitespace trimmed",
			eff:  "  SYN ( LOW | SILENT |x|y| G1 |protein_coding|CODING| T1 | 1 )",
			want: []string{"SYN", "LOW", "SILENT", "x", "y", "G1", "protein_coding", "CODING", "T1", "1", "", ""},
		},
		{name: "missing NA", eff: "NA", want: allNA()},
		{name: "missing dot", eff: ".", want: allNA()},
		{name: "missing empty", eff: "", want: allNA()},
	}
	for _, c := range cases {
		got := strings.Split(string(appendSplitEFF(nil, []byte(c.eff))), "\t")
		if len(got) != len(snpEffSplitHeaders) {
			t.Errorf("%s: got %d columns, want %d", c.name, len(got), len(snpEffSplitHeaders))
			continue
		}
		if strings.Join(got, "\x00") != strings.Join(c.want, "\x00") {
			t.Errorf("%s:\n got  %q\n want %q", c.name, got, c.want)
		}
	}
}

func allNA() []string {
	out := make([]string, len(snpEffSplitHeaders))
	for i := range out {
		out[i] = "NA"
	}
	return out
}

func TestParseEffColumnExonRank(t *testing.T) {
	e := parseEffColumn("SYN(LOW|SILENT|x|y|G1|protein_coding|CODING|T1|7|WARNING_X)")
	if e.ExonRank != "7" || e.Errors != "" || e.Warnings != "WARNING_X" || e.TranscriptID != "T1" {
		t.Fatalf("unexpected parse: %+v", e)
	}
}

func TestSuperVcfNameMatchesWarehouseSuffix(t *testing.T) {
	got := superVcfOutputName("/d/cohort" + warehouse.SuffixEffTsv)
	if !strings.HasSuffix(got, warehouse.SuffixSuperTsv) {
		t.Fatalf("%s does not end in warehouse.SuffixSuperTsv %q", got, warehouse.SuffixSuperTsv)
	}
}

func TestSplitEffColumnsOutputName(t *testing.T) {
	dir := filepath.Join(t.TempDir(), "run.tsv.d")
	if err := os.MkdirAll(dir, 0755); err != nil {
		t.Fatal(err)
	}
	in := filepath.Join(dir, "x.tsv")
	if err := os.WriteFile(in, []byte("CHROM\tEFF\nchr1\tNA\n"), 0644); err != nil {
		t.Fatal(err)
	}
	err, out := splitEffColumns(in)
	if err != nil {
		t.Fatal(err)
	}
	if out != filepath.Join(dir, "x_EFF.tsv") {
		t.Fatalf("output %s: only the trailing .tsv may be replaced", out)
	}
}

// Streaming with EFFExpand must produce byte-for-byte the same table as the
// old two-pass flow (raw EFF table, then splitEffColumns).
func TestStreamedSplitMatchesSplitEffColumns(t *testing.T) {
	vcf := strings.Join([]string{
		"##fileformat=VCFv4.2",
		`##INFO=<ID=EFF,Number=.,Type=String,Description="snpEff">`,
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
		"chr1\t100\t.\tA\tG\t50\tPASS\tEFF=NON_SYNONYMOUS_CODING(MODERATE|MISSENSE|Gcc/Acc|A12T|GENE1|protein_coding|CODING|TX1.1|2)\tGT:AD:DP:GQ\t0/1:5,5:10:99\t1/1:0,8:8:30",
		"chr1\t200\t.\tAT\tA\t40\tPASS\tDP=3\tGT:AD:DP:GQ\t0/0:3,0:3:9\t./.:.:.:.",
		"chr1\t300\t.\tC\tT\t40\tPASS\tEFF=INTERGENIC(MODIFIER||||||||);DP=4\tGT\t0/1\t0/0",
	}, "\n") + "\n"

	for _, bsaseq := range []bool{false, true} {
		dir := t.TempDir()

		rawTsv := filepath.Join(dir, "x.snpEff.tsv")
		var raw bytes.Buffer
		if err := utils.VariantsToTableStream(strings.NewReader(vcf), &raw, utils.VariantsToTableOptions{
			BSAseq: bsaseq, EFFMode: utils.EFFAlways,
		}); err != nil {
			t.Fatal(err)
		}
		if err := os.WriteFile(rawTsv, raw.Bytes(), 0644); err != nil {
			t.Fatal(err)
		}
		err, legacyOut := splitEffColumns(rawTsv)
		if err != nil {
			t.Fatal(err)
		}
		want, _ := os.ReadFile(legacyOut)

		var got bytes.Buffer
		if err := utils.VariantsToTableStream(strings.NewReader(vcf), &got, utils.VariantsToTableOptions{
			BSAseq: bsaseq, EFFExpand: appendSplitEFF, EFFExpandHeader: snpEffSplitHeaders,
		}); err != nil {
			t.Fatal(err)
		}
		if got.String() != string(want) {
			t.Errorf("bsaseq=%t streamed split differs from splitEffColumns:\n got:\n%s\n want:\n%s", bsaseq, got.String(), want)
		}
	}
}

func TestSuperVcfFingerprintTracksSidecars(t *testing.T) {
	dir := t.TempDir()
	eff := filepath.Join(dir, "x.snpEff_EFF.tsv")
	desc := filepath.Join(dir, "desc.tsv")
	prg := filepath.Join(dir, "prg.tsv")
	for _, p := range []string{eff, desc, prg} {
		if err := os.WriteFile(p, []byte("a\tb\n"), 0644); err != nil {
			t.Fatal(err)
		}
	}

	base := superVcfFingerprint(eff, desc, prg)
	if base != superVcfFingerprint(eff, desc, prg) {
		t.Fatal("fingerprint must be deterministic")
	}
	if base == superVcfFingerprint(eff, "", prg) {
		t.Error("dropping the description file must change the fingerprint")
	}
	if base == superVcfFingerprint(eff, desc, "") {
		t.Error("dropping the PRG file must change the fingerprint")
	}

	later := time.Now().Add(2 * time.Second)
	if err := os.Chtimes(desc, later, later); err != nil {
		t.Fatal(err)
	}
	if base == superVcfFingerprint(eff, desc, prg) {
		t.Error("touching the description file must change the fingerprint")
	}
}

func TestMarkerMatchesAndAtomicWrite(t *testing.T) {
	dir := t.TempDir()
	out := filepath.Join(dir, "x_SUPER_VCF.tsv")
	marker := out + ".done"

	if markerMatches(marker, "fp", out) {
		t.Fatal("no marker must not match")
	}
	if err := writeMarkerAtomic(marker, "fp"); err != nil {
		t.Fatal(err)
	}
	if _, err := os.Stat(marker + ".tmp"); err == nil {
		t.Fatal("temporary marker left behind")
	}
	if markerMatches(marker, "fp", out) {
		t.Fatal("missing output must not match")
	}
	if err := os.WriteFile(out, nil, 0644); err != nil {
		t.Fatal(err)
	}
	if markerMatches(marker, "fp", out) {
		t.Fatal("empty output must not match")
	}
	if err := os.WriteFile(out, []byte("x\n"), 0644); err != nil {
		t.Fatal(err)
	}
	if !markerMatches(marker, "fp", out) {
		t.Fatal("marker with matching fingerprint and output should match")
	}
	if markerMatches(marker, "other", out) {
		t.Fatal("different fingerprint must not match")
	}
	if markerMatches(marker, "", out) {
		t.Fatal("empty fingerprint must never match")
	}
}

func TestSnpEffFingerprintTracksConfigAndSchema(t *testing.T) {
	dir := t.TempDir()
	vcf := filepath.Join(dir, "in.vcf.gz")
	cfg := filepath.Join(dir, "snpEff.config")
	if err := os.WriteFile(vcf, []byte("x"), 0644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\n"), 0644); err != nil {
		t.Fatal(err)
	}
	a, err := snpEffRunFingerprint(vcf, dir, cfg, "db", false)
	if err != nil {
		t.Fatal(err)
	}
	if b, _ := snpEffRunFingerprint(vcf, dir, cfg, "db", true); a == b {
		t.Error("bsaseq must change the fingerprint")
	}
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\nfoo.genome : Foo\n"), 0644); err != nil {
		t.Fatal(err)
	}
	if b, _ := snpEffRunFingerprint(vcf, dir, cfg, "db", false); a == b {
		t.Error("editing snpEff.config must change the fingerprint")
	}
	if _, err := snpEffRunFingerprint(filepath.Join(dir, "missing.vcf"), dir, cfg, "db", false); err == nil {
		t.Error("missing VCF must return an error")
	}
}

// installFakeSnpEff puts a "snpEff" on PATH that echoes the input VCF (its last
// argument) to stdout, or fails when FAKE_SNPEFF_FAIL is set. It counts runs.
func installFakeSnpEff(t *testing.T) (countFile string) {
	t.Helper()
	bin := t.TempDir()
	countFile = filepath.Join(bin, "runs")
	script := "#!/bin/sh\n" +
		"echo run >> " + countFile + "\n" +
		"if [ -n \"$FAKE_SNPEFF_FAIL\" ]; then echo boom >&2; exit 3; fi\n" +
		"for a; do last=$a; done\n" +
		"cat \"$last\"\n"
	if err := os.WriteFile(filepath.Join(bin, "snpEff"), []byte(script), 0755); err != nil {
		t.Fatal(err)
	}
	t.Setenv("PATH", bin+string(os.PathListSeparator)+os.Getenv("PATH"))
	return countFile
}

func fakeRuns(t *testing.T, countFile string) int {
	b, _ := os.ReadFile(countFile)
	return strings.Count(string(b), "run")
}

func TestRunSnpEffStreamsReusesAndCleansUp(t *testing.T) {
	countFile := installFakeSnpEff(t)
	dir := t.TempDir()
	vcf := filepath.Join(dir, "cohort.vcf")
	body := "##fileformat=VCFv4.2\n" +
		`##INFO=<ID=EFF,Number=.,Type=String,Description="snpEff">` + "\n" +
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
		"chr1\t100\t.\tA\tG\t50\tPASS\tEFF=SYN(LOW|SILENT|x|y|G1|protein_coding|CODING|T1|1)\tGT\t0/1\n"
	if err := os.WriteFile(vcf, []byte(body), 0644); err != nil {
		t.Fatal(err)
	}
	cfg := filepath.Join(dir, "snpEff.config")
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\n"), 0644); err != nil {
		t.Fatal(err)
	}

	runs, err := runSnpEffDetailed([]string{vcf}, "db", dir, cfg, false)
	if err != nil {
		t.Fatal(err)
	}
	if runs[0].Reused || fakeRuns(t, countFile) != 1 {
		t.Fatalf("first run must invoke snpEff once: %+v", runs[0])
	}
	split, _ := os.ReadFile(filepath.Join(dir, "cohort.snpEff_EFF.tsv"))
	wantRow := "chr1\t100\tA\tG\t50\tSNP\tA/G\tSYN\tLOW\tSILENT\tx\ty\tG1\tprotein_coding\tCODING\tT1\t1\t\t\n"
	if !strings.Contains(string(split), wantRow) {
		t.Fatalf("split table missing expected row:\n%s", split)
	}
	for _, gone := range []string{"cohort.snpEff.tsv", "cohort.snpEff.vcf", "cohort.snpEff.tmp.vcf.gz"} {
		if _, err := os.Stat(filepath.Join(dir, gone)); err == nil {
			t.Errorf("intermediate %s must not be written", gone)
		}
	}

	runs, err = runSnpEffDetailed([]string{vcf}, "db", dir, cfg, false)
	if err != nil {
		t.Fatal(err)
	}
	if !runs[0].Reused || fakeRuns(t, countFile) != 1 {
		t.Fatalf("second run must reuse outputs without invoking snpEff: %+v", runs[0])
	}

	later := time.Now().Add(2 * time.Second)
	if err := os.Chtimes(vcf, later, later); err != nil {
		t.Fatal(err)
	}
	t.Setenv("FAKE_SNPEFF_FAIL", "1")
	if _, err := runSnpEffDetailed([]string{vcf}, "db", dir, cfg, false); err == nil || !strings.Contains(err.Error(), "boom") {
		t.Fatalf("expected snpEff failure with stderr, got %v", err)
	}
	if _, err := os.Stat(filepath.Join(dir, "cohort.snpEff.done")); err == nil {
		t.Error("a failed rerun must invalidate the reuse marker")
	}
	entries, _ := os.ReadDir(dir)
	for _, e := range entries {
		if strings.Contains(e.Name(), ".tmp") {
			t.Errorf("failed run left temporary %s", e.Name())
		}
	}
}

func TestCreateSuperVcfWithInputsReusesFinalTable(t *testing.T) {
	installFakeSnpEff(t)
	dir := t.TempDir()
	vcf := filepath.Join(dir, "cohort.vcf")
	body := "##fileformat=VCFv4.2\n" +
		`##INFO=<ID=EFF,Number=.,Type=String,Description="snpEff">` + "\n" +
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
		"chr1\t100\t.\tA\tG\t50\tPASS\tEFF=SYN(LOW|SILENT|x|y|G1|protein_coding|CODING|T1|1)\tGT\t0/1\n"
	if err := os.WriteFile(vcf, []byte(body), 0644); err != nil {
		t.Fatal(err)
	}
	cfg := filepath.Join(dir, "snpEff.config")
	desc := filepath.Join(dir, "desc.tsv")
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\n"), 0644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(desc, []byte("G1\tfirst description\n"), 0644); err != nil {
		t.Fatal(err)
	}
	geneDesc, err := readGeneDescriptions(desc)
	if err != nil {
		t.Fatal(err)
	}
	inputs := &SuperVcfInputs{DB: "db", SnpEffDir: dir, ConfigPath: cfg, GeneDesc: geneDesc, DescPath: desc}

	out, err := CreateSuperVcfWithInputs([]string{vcf}, false, inputs)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasSuffix(out[0], ".snpEff_EFF_SUPER_VCF.tsv") {
		t.Fatalf("output %s must keep the warehouse suffix", out[0])
	}
	first, _ := os.Stat(out[0])

	// Unchanged inputs: final table is reused, not rewritten.
	time.Sleep(20 * time.Millisecond)
	if _, err := CreateSuperVcfWithInputs([]string{vcf}, false, inputs); err != nil {
		t.Fatal(err)
	}
	second, _ := os.Stat(out[0])
	if !second.ModTime().Equal(first.ModTime()) {
		t.Fatal("unchanged inputs must reuse the Super VCF table")
	}

	// A changed description file must rebuild the final table.
	if err := os.WriteFile(desc, []byte("G1\tsecond description\n"), 0644); err != nil {
		t.Fatal(err)
	}
	later := time.Now().Add(2 * time.Second)
	_ = os.Chtimes(desc, later, later)
	inputs.GeneDesc, _ = readGeneDescriptions(desc)
	if _, err := CreateSuperVcfWithInputs([]string{vcf}, false, inputs); err != nil {
		t.Fatal(err)
	}
	b, _ := os.ReadFile(out[0])
	if !strings.Contains(string(b), "second description") {
		t.Fatalf("changed description file must rebuild the table:\n%s", b)
	}
}
