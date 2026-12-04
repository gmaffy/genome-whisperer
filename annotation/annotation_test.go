package annotation

import (
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestReadPrgBlastFileShortRowsDoNotPanic(t *testing.T) {
	dir := t.TempDir()
	prgPath := filepath.Join(dir, "prg.tsv")

	// Standard 14-column header where Eval is at index 12 (past qseqIdx=0, qlenIdx=1, lengthIdx=5).
	// Rows with 6..12 columns previously bypassed the bounds check and panicked on fields[evalIdx].
	content := strings.Join([]string{
		"QseqID\tQlen\tSseqID\tSlen\tPercIdent\tLength\tMISMATCH\tGAPOPEN\tQstart\tQend\tSstart\tSend\tEval\tBitscore",
		"gene1\t500\tPRG1\t510\t88.5\t450\t10\t1\t1\t450\t1\t450\t1e-120\t600",
		"short6\t500\tPRG2\t510\t75.0\t400",
		"short12\t500\tPRG3\t510\t75.0\t400\t10\t1\t1\t400\t1\t400",
		"gene2\t300\tPRG4\t300\t95.0\t290\t5\t0\t1\t290\t1\t290\t1e-90\t500",
	}, "\n") + "\n"

	if err := os.WriteFile(prgPath, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}

	got, err := readPrgBlastFile(prgPath)
	if err != nil {
		t.Fatalf("readPrgBlastFile returned unexpected error: %v", err)
	}
	if len(got) != 2 {
		t.Fatalf("got %d entries, want 2: %+v", len(got), got)
	}
	if got["gene1"] != (prgEntry{percIdent: "88.5", qlenMatchLen: "450/500", eval: "1e-120"}) {
		t.Errorf("unexpected gene1 entry: %+v", got["gene1"])
	}
	if got["gene2"] != (prgEntry{percIdent: "95.0", qlenMatchLen: "290/300", eval: "1e-90"}) {
		t.Errorf("unexpected gene2 entry: %+v", got["gene2"])
	}
}

func TestReadPrgBlastFileMissingColumns(t *testing.T) {
	dir := t.TempDir()
	prgPath := filepath.Join(dir, "bad_prg.tsv")
	if err := os.WriteFile(prgPath, []byte("QseqID\tQlen\tLength\n"), 0644); err != nil {
		t.Fatal(err)
	}

	_, err := readPrgBlastFile(prgPath)
	if err == nil {
		t.Fatal("expected error for missing PRG columns, got nil")
	}
	if !strings.Contains(err.Error(), "PercIdent") || !strings.Contains(err.Error(), "Eval") {
		t.Errorf("unexpected error message: %v", err)
	}
}

func TestCreateSuperVcfFailsFastBeforeSnpEff(t *testing.T) {
	dir := t.TempDir()
	missingPrg := filepath.Join(dir, "does_not_exist.tsv")
	missingDesc := filepath.Join(dir, "does_not_exist_desc.tsv")

	// Use a missing VCF and bogus DB: if CreateSuperVcf validates sidecars before
	// invoking RunSnpEff, we must get the sidecar open error, not a snpEff error.
	if err, _ := CreateSuperVcf([]string{"/no/such/file.vcf.gz"}, "fake_db", false, "", missingPrg); err == nil {
		t.Fatal("expected error for missing PRG file")
	} else if !strings.Contains(err.Error(), "PRG blast file") {
		t.Errorf("expected PRG error before snpEff runs, got: %v", err)
	}

	if err, _ := CreateSuperVcf([]string{"/no/such/file.vcf.gz"}, "fake_db", false, missingDesc, ""); err == nil {
		t.Fatal("expected error for missing description file")
	} else if !strings.Contains(err.Error(), "description file") {
		t.Errorf("expected description error before snpEff runs, got: %v", err)
	}
}

func TestValidateSuperVcfInputs(t *testing.T) {
	dir := t.TempDir()

	if err := ValidateSuperVcfInputs("", "", ""); err == nil {
		t.Fatal("expected error for empty db")
	}

	badDesc := filepath.Join(dir, "bad_desc.tsv")
	if err := os.WriteFile(badDesc, []byte("only_one_column\n"), 0644); err != nil {
		t.Fatal(err)
	}
	if err := ValidateSuperVcfInputs("some_db", badDesc, ""); err == nil || !strings.Contains(err.Error(), "description file") {
		t.Errorf("expected description format error, got: %v", err)
	}

	missingPrg := filepath.Join(dir, "missing_prg.tsv")
	if err := ValidateSuperVcfInputs("some_db", "", missingPrg); err == nil || !strings.Contains(err.Error(), "PRG blast file") {
		t.Errorf("expected PRG open error, got: %v", err)
	}
}

func TestAnnotateSuperVcfFileOptionalSidecars(t *testing.T) {
	header := "CHROM\tPOS\tREF\tALT\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID"
	row1 := "chr1\t100\tA\tG\tG1\tG1.1"
	row2 := "chr1\t200\tC\tT\tG2\tG2.1"

	prgMap := map[string]prgEntry{
		"G1": {percIdent: "85.0", qlenMatchLen: "400/500", eval: "1e-50"},
	}
	geneDesc := map[string]string{
		"G1": "NBS-LRR resistance protein",
	}

	cases := []struct {
		name      string
		desc      map[string]string
		prg       map[string]prgEntry
		wantRow1  string
		wantRow2  string
	}{
		{
			name:     "neither prg nor desc",
			desc:     nil,
			prg:      nil,
			wantRow1: row1 + "\t0\t0\t0\tNA",
			wantRow2: row2 + "\t0\t0\t0\tNA",
		},
		{
			name:     "desc only (no prg)",
			desc:     geneDesc,
			prg:      nil,
			wantRow1: row1 + "\t0\t0\t0\tNBS-LRR resistance protein",
			wantRow2: row2 + "\t0\t0\t0\tNA",
		},
		{
			name:     "prg only (no desc)",
			desc:     nil,
			prg:      prgMap,
			wantRow1: row1 + "\t85.0\t400/500\t1e-50\tNA",
			wantRow2: row2 + "\t0\t0\t0\tNA",
		},
		{
			name:     "both prg and desc",
			desc:     geneDesc,
			prg:      prgMap,
			wantRow1: row1 + "\t85.0\t400/500\t1e-50\tNBS-LRR resistance protein",
			wantRow2: row2 + "\t0\t0\t0\tNA",
		},
	}

	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			dir := t.TempDir()
			inPath := filepath.Join(dir, "sample.snpEff_EFF.tsv")
			if err := os.WriteFile(inPath, []byte(header+"\n"+row1+"\n"+row2+"\n"), 0644); err != nil {
				t.Fatal(err)
			}

			outPath, err := annotateSuperVcfFile(inPath, tc.desc, tc.prg)
			if err != nil {
				t.Fatalf("annotateSuperVcfFile failed: %v", err)
			}

			raw, err := os.ReadFile(outPath)
			if err != nil {
				t.Fatalf("reading output: %v", err)
			}
			lines := strings.Split(strings.TrimSuffix(string(raw), "\n"), "\n")
			if len(lines) != 3 {
				t.Fatalf("got %d lines, want 3:\n%s", len(lines), string(raw))
			}
			wantHeader := header + "\tPercIdent\tQLEN/MATCH_LEN\tEval\tDescription"
			if lines[0] != wantHeader {
				t.Errorf("header = %q, want %q", lines[0], wantHeader)
			}
			if lines[1] != tc.wantRow1 {
				t.Errorf("row1 = %q, want %q", lines[1], tc.wantRow1)
			}
			if lines[2] != tc.wantRow2 {
				t.Errorf("row2 = %q, want %q", lines[2], tc.wantRow2)
			}
		})
	}
}

func TestAnnotateSuperVcfFileHandlesLineOver10MB(t *testing.T) {
	dir := t.TempDir()
	inPath := filepath.Join(dir, "wide.snpEff_EFF.tsv")

	// Build a single row larger than the previous 10 MB scanner cap (~11 MB) to
	// verify no silent truncation occurs.
	padding := strings.Repeat("A", 11*1024*1024)
	content := "CHROM\tPOS\tREF\tALT\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID\n" +
		"chr1\t100\t" + padding + "\tG\tG1\tG1.1\n" +
		"chr1\t200\tC\tT\tG2\tG2.1\n"

	if err := os.WriteFile(inPath, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}

	outPath, err := annotateSuperVcfFile(inPath, nil, nil)
	if err != nil {
		t.Fatalf("annotateSuperVcfFile failed on >10MB line: %v", err)
	}

	raw, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatalf("reading output: %v", err)
	}
	lines := strings.Split(strings.TrimSuffix(string(raw), "\n"), "\n")
	if len(lines) != 3 {
		t.Fatalf("got %d lines, want 3 (wide line was truncated)", len(lines))
	}
	if !strings.HasPrefix(lines[2], "chr1\t200\tC\tT\tG2\tG2.1\t0\t0\t0\tNA") {
		t.Errorf("trailing row missing or corrupt: %q", lines[2])
	}
}

func TestPrepareSuperVcfInputsSymlinkAndBuiltDBCheck(t *testing.T) {
	tmp := t.TempDir()

	// Emulate a Bioconda/Homebrew layout where <tmp>/bin/snpEff is a symlink to
	// <tmp>/share/snpeff/snpEff and snpEff.config sits beside the target.
	binDir := filepath.Join(tmp, "bin")
	shareDir := filepath.Join(tmp, "share", "snpeff")
	if err := os.MkdirAll(binDir, 0755); err != nil {
		t.Fatal(err)
	}
	if err := os.MkdirAll(filepath.Join(shareDir, "data", "squash_v1.1"), 0755); err != nil {
		t.Fatal(err)
	}

	// Fake launcher: supports `-c <cfg> databases` for built-in DB fallback, and
	// records invocations so we can verify locally built custom DBs need 0 JVM runs.
	markerLog := filepath.Join(tmp, "snpeff_invocations.log")
	launcher := filepath.Join(shareDir, "snpEff")
	script := "#!/usr/bin/env bash\necho \"$*\" >> " + markerLog + "\n" +
		"if [[ \"$*\" == *\"databases\"* ]]; then\n  printf \"athaliana\\tArabidopsis_thaliana\\n\"\n  exit 0\nfi\nexit 1\n"
	if err := os.WriteFile(launcher, []byte(script), 0755); err != nil {
		t.Fatal(err)
	}
	if err := os.Symlink(launcher, filepath.Join(binDir, "snpEff")); err != nil {
		t.Fatal(err)
	}

	cfgPath := filepath.Join(shareDir, "snpEff.config")
	if err := os.WriteFile(cfgPath, []byte("data.dir = ./data\nsquash_v1.1.genome : squash\n"), 0644); err != nil {
		t.Fatal(err)
	}

	t.Setenv("PATH", binDir+string(os.PathListSeparator)+os.Getenv("PATH"))

	// 1. Declared in snpEff.config, but snpEffectPredictor.bin is missing (failed build).
	if err := ValidateSuperVcfInputs("squash_v1.1", "", ""); err == nil {
		t.Fatal("expected preflight failure when snpEffectPredictor.bin is missing")
	} else if !strings.Contains(err.Error(), "not built") {
		t.Errorf("expected 'not built' error, got: %v", err)
	}

	// 2. Write snpEffectPredictor.bin + sidecars -> succeeds without invoking snpEff JVM.
	predictor := filepath.Join(shareDir, "data", "squash_v1.1", "snpEffectPredictor.bin")
	if err := os.WriteFile(predictor, []byte("bin"), 0644); err != nil {
		t.Fatal(err)
	}
	descPath := filepath.Join(tmp, "desc.tsv")
	if err := os.WriteFile(descPath, []byte("G1\tResistance protein\n"), 0644); err != nil {
		t.Fatal(err)
	}
	prgPath := filepath.Join(tmp, "prg.tsv")
	prgContent := "QseqID\tQlen\tPercIdent\tLength\tEval\nG1\t500\t91.2\t480\t1e-80\n"
	if err := os.WriteFile(prgPath, []byte(prgContent), 0644); err != nil {
		t.Fatal(err)
	}

	inputs, err := PrepareSuperVcfInputs("squash_v1.1", descPath, prgPath)
	if err != nil {
		t.Fatalf("PrepareSuperVcfInputs failed: %v", err)
	}
	if inputs.ConfigPath != cfgPath || inputs.SnpEffDir != shareDir {
		t.Errorf("unexpected snpEff paths: dir=%q cfg=%q", inputs.SnpEffDir, inputs.ConfigPath)
	}
	if inputs.GeneDesc["G1"] != "Resistance protein" {
		t.Errorf("unexpected preloaded GeneDesc: %+v", inputs.GeneDesc)
	}
	if inputs.PrgMap["G1"].eval != "1e-80" {
		t.Errorf("unexpected preloaded PrgMap: %+v", inputs.PrgMap)
	}
	if _, statErr := os.Stat(markerLog); statErr == nil {
		t.Errorf("expected zero snpEff CLI invocations for locally built custom DB, but log exists")
	}

	// 3. Built-in DB not declared in plain snpEff.config falls back to `snpEff -c <cfg> databases`.
	builtinPred := filepath.Join(shareDir, "data", "athaliana", "snpEffectPredictor.bin")
	if err := os.MkdirAll(filepath.Dir(builtinPred), 0755); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(builtinPred, []byte("bin"), 0644); err != nil {
		t.Fatal(err)
	}
	if _, err := PrepareSuperVcfInputs("athaliana", "", ""); err != nil {
		t.Fatalf("expected built-in DB with predictor + databases match to pass, got: %v", err)
	}
}
