package annotation

import (
	"bytes"
	"compress/flate"
	"compress/gzip"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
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
	a, err := snpEffRunFingerprint(vcf, dir, cfg, "db", SnpEffOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if b, _ := snpEffRunFingerprint(vcf, dir, cfg, "db", SnpEffOptions{BSAseq: true}); a == b {
		t.Error("bsaseq must change the fingerprint")
	}
	if b, _ := snpEffRunFingerprint(vcf, dir, cfg, "db", SnpEffOptions{Canonical: true}); a == b {
		t.Error("canonical must change the fingerprint")
	}
	if b, _ := snpEffRunFingerprint(vcf, dir, cfg, "db", SnpEffOptions{UpDownStreamLen: 2000}); a == b {
		t.Error("up-down-stream-len must change the fingerprint")
	}
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\nfoo.genome : Foo\n"), 0644); err != nil {
		t.Fatal(err)
	}
	if b, _ := snpEffRunFingerprint(vcf, dir, cfg, "db", SnpEffOptions{}); a == b {
		t.Error("editing snpEff.config must change the fingerprint")
	}
	if _, err := snpEffRunFingerprint(filepath.Join(dir, "missing.vcf"), dir, cfg, "db", SnpEffOptions{}); err == nil {
		t.Error("missing VCF must return an error")
	}
}

// installFakeSnpEff puts a "snpEff" on PATH that echoes the input VCF (its last
// argument, or stdin when "-") to stdout, or fails when FAKE_SNPEFF_FAIL is set.
func installFakeSnpEff(t *testing.T) (countFile string) {
	t.Helper()
	bin := t.TempDir()
	countFile = filepath.Join(bin, "runs")
	script := "#!/bin/sh\n" +
		"echo run >> " + countFile + "\n" +
		"if [ -n \"$FAKE_SNPEFF_FAIL\" ]; then echo boom >&2; exit 3; fi\n" +
		"for a; do last=$a; done\n" +
		"if [ \"$last\" = \"-\" ]; then cat; else cat \"$last\"; fi\n"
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
		`##INFO=<ID=ANN,Number=.,Type=String,Description="snpEff">` + "\n" +
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
		"chr1\t100\t.\tA\tG\t50\tPASS\tANN=G|synonymous_variant|LOW|G1|G1|transcript|T1|protein_coding|1/5|c.3A>G|p.Ala1Ala|3/300|3/300|1/100||\tGT\t0/1\n"
	if err := os.WriteFile(vcf, []byte(body), 0644); err != nil {
		t.Fatal(err)
	}
	cfg := filepath.Join(dir, "snpEff.config")
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\n"), 0644); err != nil {
		t.Fatal(err)
	}

	runs, err := runSnpEffDetailed([]string{vcf}, "db", dir, cfg, SnpEffOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if runs[0].Reused || fakeRuns(t, countFile) != 1 {
		t.Fatalf("first run must invoke snpEff once: %+v", runs[0])
	}
	if _, err := os.Stat(filepath.Join(dir, "cohort.snpEff.vcf.gz.tbi")); err != nil {
		t.Fatalf("expected single-pass .tbi index to exist: %v", err)
	}
	split, _ := os.ReadFile(filepath.Join(dir, "cohort.snpEff_EFF.tsv"))
	wantRow := "chr1\t100\tA\tG\t50\tSNP\tA/G\tG\tsynonymous_variant\tLOW\tSILENT\tc.3A>G\tp.Ala1Ala\tG1\tprotein_coding\tCODING\tT1\t1/5\t\t\n"
	if !strings.Contains(string(split), wantRow) {
		t.Fatalf("split table missing expected row:\n got:\n%s\n want substring:\n%s", split, wantRow)
	}
	for _, gone := range []string{"cohort.snpEff.tsv", "cohort.snpEff.vcf", "cohort.snpEff.tmp.vcf.gz"} {
		if _, err := os.Stat(filepath.Join(dir, gone)); err == nil {
			t.Errorf("intermediate %s must not be written", gone)
		}
	}

	runs, err = runSnpEffDetailed([]string{vcf}, "db", dir, cfg, SnpEffOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if !runs[0].Reused || fakeRuns(t, countFile) != 1 {
		t.Fatalf("second run must reuse outputs without invoking snpEff: %+v", runs[0])
	}

	// Removing the companion .tbi index must invalidate reuse.
	if err := os.Remove(filepath.Join(dir, "cohort.snpEff.vcf.gz.tbi")); err != nil {
		t.Fatal(err)
	}
	runs, err = runSnpEffDetailed([]string{vcf}, "db", dir, cfg, SnpEffOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if runs[0].Reused || fakeRuns(t, countFile) != 2 {
		t.Fatalf("missing .tbi must force re-run, got %+v (runs=%d)", runs[0], fakeRuns(t, countFile))
	}

	later := time.Now().Add(2 * time.Second)
	if err := os.Chtimes(vcf, later, later); err != nil {
		t.Fatal(err)
	}
	t.Setenv("FAKE_SNPEFF_FAIL", "1")
	if _, err := runSnpEffDetailed([]string{vcf}, "db", dir, cfg, SnpEffOptions{}); err == nil || !strings.Contains(err.Error(), "boom") {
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
		`##INFO=<ID=ANN,Number=.,Type=String,Description="snpEff">` + "\n" +
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
		"chr1\t100\t.\tA\tG\t50\tPASS\tANN=G|synonymous_variant|LOW|G1|G1|transcript|T1|protein_coding|1/5|c.3A>G|p.Ala1Ala|3/300|3/300|1/100||\tGT\t0/1\n"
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

	out, err := CreateSuperVcfWithInputs([]string{vcf}, SnpEffOptions{}, inputs)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasSuffix(out[0], ".snpEff_EFF_SUPER_VCF.tsv") {
		t.Fatalf("output %s must keep the warehouse suffix", out[0])
	}
	first, _ := os.Stat(out[0])

	// Unchanged inputs: final table is reused, not rewritten.
	time.Sleep(20 * time.Millisecond)
	if _, err := CreateSuperVcfWithInputs([]string{vcf}, SnpEffOptions{}, inputs); err != nil {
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
	if _, err := CreateSuperVcfWithInputs([]string{vcf}, SnpEffOptions{}, inputs); err != nil {
		t.Fatal(err)
	}
	b, _ := os.ReadFile(out[0])
	if !strings.Contains(string(b), "second description") {
		t.Fatalf("changed description file must rebuild the table:\n%s", b)
	}
}

func TestAppendSplitAnnotationStandardANNAndLegacyFallback(t *testing.T) {
	cases := []struct {
		name string
		ann  string
		eff  string
		alts [][]byte
		want []string
	}{
		{
			name: "standard ANN missense",
			ann:  "G|missense_variant|MODERATE|GENE1|GID1|transcript|TX1.1|protein_coding|2/10|c.34G>A|p.Ala12Thr|100/500|34/300|12/100||",
			want: []string{"G", "missense_variant", "MODERATE", "MISSENSE", "c.34G>A", "p.Ala12Thr", "GENE1", "protein_coding", "CODING", "TX1.1", "2/10", "", ""},
		},
		{
			name: "spanning deletion * is skipped for real ALT allele",
			ann:  "*|frameshift_variant|HIGH|G_DEL|G_DEL|transcript|T_DEL|protein_coding|1/3|c.1delA|p.Met1fs|||||,*|missense_variant|MODERATE|G_DEL|G_DEL|transcript|T_DEL2|protein_coding|1/3|||||||,G|missense_variant|MODERATE|GENE1|GID1|transcript|TX1|protein_coding|2/5|c.10A>G|p.Lys4Glu|10/100|10/100|4/33||",
			want: []string{"G", "missense_variant", "MODERATE", "MISSENSE", "c.10A>G", "p.Lys4Glu", "GENE1", "protein_coding", "CODING", "TX1", "2/5", "", ""},
		},
		{
			name: "multiallelic picks highest impact allele",
			ann:  "T|synonymous_variant|LOW|GENE1|GID1|transcript|TX1|protein_coding|1/5|c.9A>T|p.Ala3Ala||9/300|||,G|stop_gained|HIGH|GENE1|GID1|transcript|TX1|protein_coding|1/5|c.9A>G|p.Gln3*||9/300|||",
			want: []string{"G", "stop_gained", "HIGH", "NONSENSE", "c.9A>G", "p.Gln3*", "GENE1", "protein_coding", "CODING", "TX1", "1/5", "", ""},
		},
		{
			name: "Gene_Name empty falls back to Gene_ID and HGVS.c empty falls back to Distance",
			ann:  "C|upstream_gene_variant|MODIFIER||Soltu.DM.01G000100|transcript|Soltu.DM.01G000100.1|protein_coding|||||||1420|WARNING_TRANSCRIPT_NO_START_CODON&ERROR_CHROMOSOME_NOT_FOUND",
			want: []string{"C", "upstream_gene_variant", "MODIFIER", "", "1420", "", "Soltu.DM.01G000100", "protein_coding", "CODING", "Soltu.DM.01G000100.1", "", "ERROR_CHROMOSOME_NOT_FOUND", "WARNING_TRANSCRIPT_NO_START_CODON"},
		},
		{
			name: "legacy EFF fallback derives allele from non-star ALT",
			eff:  "NON_SYNONYMOUS_CODING(MODERATE|MISSENSE|Gcc/Acc|A12T|GENE1|protein_coding|CODING|TX1.1|2)",
			alts: [][]byte{[]byte("*"), []byte("T")},
			want: []string{"T", "NON_SYNONYMOUS_CODING", "MODERATE", "MISSENSE", "Gcc/Acc", "A12T", "GENE1", "protein_coding", "CODING", "TX1.1", "2", "", ""},
		},
		{
			name: "missing both ANN and EFF emits 13 NAs",
			want: []string{"NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA"},
		},
	}

	for _, c := range cases {
		t.Run(c.name, func(t *testing.T) {
			got := strings.Split(string(appendSplitAnnotation(nil, []byte(c.ann), []byte(c.eff), c.alts)), "\t")
			if len(got) != len(snpEffAnnHeaders) {
				t.Fatalf("got %d cols, want %d: %q", len(got), len(snpEffAnnHeaders), got)
			}
			if !slices.Equal(got, c.want) {
				t.Errorf("\n got  %q\n want %q", got, c.want)
			}
		})
	}
}

func TestBuildSnpEffArgsStandardANN(t *testing.T) {
	args := buildSnpEffArgs("/cfg/snpEff.config", "/out/x.html", "squash_v1", "/in/x.vcf.gz", SnpEffOptions{
		Canonical:       true,
		UpDownStreamLen: 2000,
		Verbose:         true,
	})
	if slices.Contains(args, "-o") || slices.Contains(args, "gatk") {
		t.Fatalf("standard ANN mode must not pass -o gatk: %v", args)
	}
	want := []string{"-c", "/cfg/snpEff.config", "-stats", "/out/x.html", "-noLog", "-canon", "-ud", "2000", "-v", "squash_v1", "/in/x.vcf.gz"}
	if !slices.Equal(args, want) {
		t.Fatalf("args = %v, want %v", args, want)
	}

	noStatsArgs := buildSnpEffArgs("/cfg/snpEff.config", "/out/x.html", "squash_v1", "-", SnpEffOptions{NoStats: true})
	if !slices.Contains(noStatsArgs, "-noStats") || slices.Contains(noStatsArgs, "-stats") {
		t.Fatalf("NoStats=true must emit -noStats without -stats: %v", noStatsArgs)
	}
}

func TestSnpEffDefaultHeapGBAndPlanContigShards(t *testing.T) {
	if got := snpEffDefaultHeapGB(0, 1); got != 4 {
		t.Errorf("unknown mem default heap = %d, want 4", got)
	}
	if got := snpEffDefaultHeapGB(32, 1); got != 16 {
		t.Errorf("32GB single-worker heap = %d, want 16", got)
	}
	if got := snpEffDefaultHeapGB(32, 4); got != 6 {
		t.Errorf("32GB 4-worker heap = %d, want 6", got)
	}
	if got := maxScatterWorkers(SnpEffOptions{Threads: 8}, 12); got > 3 {
		t.Errorf("12GB RAM should cap scatter workers to <= 3, got %d", got)
	}

	contigs := []contigCount{
		{name: "chr1", records: 100},
		{name: "chr2", records: 100},
		{name: "chr3", records: 10},
		{name: "chr4", records: 10},
	}
	shards := planContigShards(contigs, 3)
	if len(shards) != 3 {
		t.Fatalf("expected 3 shards, got %v", shards)
	}
	var flat []string
	for _, s := range shards {
		flat = append(flat, s...)
	}
	if !slices.Equal(flat, []string{"chr1", "chr2", "chr3", "chr4"}) {
		t.Fatalf("shards broke contig order: %v", shards)
	}
}

func TestRunSnpEffScatterGatherMultiChrom(t *testing.T) {
	if _, err := exec.LookPath("bcftools"); err != nil {
		t.Skip("bcftools not installed")
	}

	countFile := installFakeSnpEff(t)
	dir := t.TempDir()
	inVcfGz := filepath.Join(dir, "multi.vcf.gz")

	vcfBody := strings.Join([]string{
		"##fileformat=VCFv4.2",
		"##contig=<ID=chr1,length=1000>",
		"##contig=<ID=chr2,length=1000>",
		"##contig=<ID=chr3,length=1000>",
		`##INFO=<ID=ANN,Number=.,Type=String,Description="snpEff">`,
		`##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">`,
		"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
		"chr1\t100\t.\tA\tG\t50\tPASS\tANN=G|missense_variant|MODERATE|G1|G1|transcript|T1|protein_coding|1/3|c.10A>G|p.Lys4Glu|10/100|10/100|4/33||\tGT\t0/1",
		"chr2\t200\t.\tC\tT\t60\tPASS\tANN=T|stop_gained|HIGH|G2|G2|transcript|T2|protein_coding|2/4|c.20C>T|p.Gln7*|20/100|20/100|7/33||\tGT\t1/1",
		"chr3\t300\t.\tG\tA\t40\tPASS\tANN=A|synonymous_variant|LOW|G3|G3|transcript|T3|protein_coding|1/2|c.3G>A|p.Ala1Ala|3/100|3/100|1/33||\tGT\t0/1",
	}, "\n") + "\n"

	// Build a valid BGZF + TBI indexed multi-chromosome input VCF in pure Go.
	f, err := os.Create(inVcfGz)
	if err != nil {
		t.Fatal(err)
	}
	bw := utils.NewBGZFWriterPool(f, flate.DefaultCompression, 2)
	var idxEntries []utils.TabixIndexEntry
	for _, line := range strings.Split(strings.TrimSuffix(vcfBody, "\n"), "\n") {
		raw := []byte(line + "\n")
		if strings.HasPrefix(line, "#") {
			_, _ = bw.Write(raw)
			continue
		}
		cols := strings.Split(line, "\t")
		bw.Reserve(len(raw))
		begV := bw.Pos()
		_, _ = bw.Write(raw)
		pos := 100
		if cols[0] == "chr2" {
			pos = 200
		} else if cols[0] == "chr3" {
			pos = 300
		}
		idxEntries = append(idxEntries, utils.TabixIndexEntry{
			Chrom: cols[0], Beg: pos - 1, End: pos, BegV: begV, EndV: bw.Pos(),
		})
	}
	if err := bw.Close(); err != nil {
		t.Fatal(err)
	}
	if err := f.Close(); err != nil {
		t.Fatal(err)
	}
	if err := utils.WriteTabix(inVcfGz+".tbi", bw, idxEntries); err != nil {
		t.Fatal(err)
	}

	cfg := filepath.Join(dir, "snpEff.config")
	if err := os.WriteFile(cfg, []byte("data.dir = ./data/\n"), 0644); err != nil {
		t.Fatal(err)
	}

	runs, err := runSnpEffDetailed([]string{inVcfGz}, "db", dir, cfg, SnpEffOptions{Threads: 2})
	if err != nil {
		t.Fatalf("scatter runSnpEffDetailed failed: %v", err)
	}
	if fakeRuns(t, countFile) < 2 {
		t.Fatalf("expected scatter-gather to invoke snpEff >= 2 times, got %d", fakeRuns(t, countFile))
	}

	// Verify concatenated TSV has exactly 1 header + 3 ordered records.
	tsvBytes, err := os.ReadFile(runs[0].SplitTsv)
	if err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimRight(string(tsvBytes), "\n"), "\n")
	if len(lines) != 4 {
		t.Fatalf("expected 4 TSV lines (header + 3 records), got %d:\n%s", len(lines), string(tsvBytes))
	}
	if !strings.HasPrefix(lines[1], "chr1\t100\t") || !strings.HasPrefix(lines[2], "chr2\t200\t") || !strings.HasPrefix(lines[3], "chr3\t300\t") {
		t.Fatalf("records out of dictionary order:\n%s", string(tsvBytes))
	}

	// Verify concatenated BGZF VCF is readable and indexed.
	if !hasVcfIndex(runs[0].VcfGz) {
		t.Fatalf("expected concatenated VCF %s to be indexed", runs[0].VcfGz)
	}
	vf, err := os.Open(runs[0].VcfGz)
	if err != nil {
		t.Fatal(err)
	}
	defer vf.Close()
	gz, err := gzip.NewReader(vf)
	if err != nil {
		t.Fatal(err)
	}
	defer gz.Close()
	allVcf, err := io.ReadAll(gz)
	if err != nil {
		t.Fatal(err)
	}
	for _, want := range []string{"chr1\t100\t", "chr2\t200\t", "chr3\t300\t"} {
		if !strings.Contains(string(allVcf), want) {
			t.Errorf("concatenated VCF missing %q", want)
		}
	}

	// Second run reuses cleanly without re-running snpEff.
	runs2, err := runSnpEffDetailed([]string{inVcfGz}, "db", dir, cfg, SnpEffOptions{Threads: 2})
	if err != nil {
		t.Fatal(err)
	}
	if !runs2[0].Reused {
		t.Fatal("expected second scatter run to reuse outputs")
	}
}
