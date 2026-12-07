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
	if got["gene1"].percIdent != "88.5" || got["gene1"].matchLenQlen != "450/500" || got["gene1"].eval != "1e-120" {
		t.Errorf("unexpected gene1 entry: %+v", got["gene1"])
	}
	if got["gene2"].percIdent != "95.0" || got["gene2"].matchLenQlen != "290/300" || got["gene2"].eval != "1e-90" {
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
		"G1": {percIdent: "85.0", matchLenQlen: "400/500", eval: "1e-50"},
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
			wantRow1: row1 + "\tNA\tNA\tNA\tNA",
			wantRow2: row2 + "\tNA\tNA\tNA\tNA",
		},
		{
			name:     "desc only (no prg)",
			desc:     geneDesc,
			prg:      nil,
			wantRow1: row1 + "\tNA\tNA\tNA\tNBS-LRR resistance protein",
			wantRow2: row2 + "\tNA\tNA\tNA\tNA",
		},
		{
			name:     "prg only (no desc)",
			desc:     nil,
			prg:      prgMap,
			wantRow1: row1 + "\t85.0\t400/500\t1e-50\tNA",
			wantRow2: row2 + "\tNA\tNA\tNA\tNA",
		},
		{
			name:     "both prg and desc",
			desc:     geneDesc,
			prg:      prgMap,
			wantRow1: row1 + "\t85.0\t400/500\t1e-50\tNBS-LRR resistance protein",
			wantRow2: row2 + "\tNA\tNA\tNA\tNA",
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
			wantHeader := header + "\tPercIdent\tMATCH_LEN/QLEN\tEval\tDescription"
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
	if !strings.HasPrefix(lines[2], "chr1\t200\tC\tT\tG2\tG2.1\tNA\tNA\tNA\tNA") {
		t.Errorf("trailing row missing or corrupt: %q", lines[2])
	}
}

func TestReadPrgBlastFileKeepsBestHitOnDuplicates(t *testing.T) {
	dir := t.TempDir()
	prgPath := filepath.Join(dir, "raw_multi_hit.tsv")

	// Sorted best-to-worst (standard blastp output): previously the last/worst
	// row overwrote the best hit. Also tests Eval==0 tie-breaking on Bitscore
	// and CRLF handling.
	content := strings.Join([]string{
		"QseqID\tQlen\tSseqID\tSlen\tPercIdent\tLength\tMISMATCH\tGAPOPEN\tQstart\tQend\tSstart\tSend\tEval\tBitscore",
		"geneA\t500\tPRG_BEST\t510\t92.5\t490\t10\t0\t1\t490\t1\t490\t1e-140\t720",
		"geneA\t500\tPRG_WORST\t510\t45.0\t200\t80\t4\t1\t200\t1\t200\t1e-5\t90",
		"geneB\t800\tPRG_TIE_LOW\t800\t80.0\t700\t20\t1\t1\t700\t1\t700\t0.0\t620",
		"geneB\t800\tPRG_TIE_HIGH\t800\t98.0\t790\t5\t0\t1\t790\t1\t790\t0.0\t950",
		"geneB\t800\tPRG_TIE_DUP\t800\t97.0\t785\t6\t0\t1\t785\t1\t785\t0.0\t950",
		"",
	}, "\r\n")

	if err := os.WriteFile(prgPath, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}

	got, err := readPrgBlastFile(prgPath)
	if err != nil {
		t.Fatalf("readPrgBlastFile failed: %v", err)
	}
	if len(got) != 2 {
		t.Fatalf("got %d entries, want 2: %+v", len(got), got)
	}
	if got["geneA"].eval != "1e-140" || got["geneA"].percIdent != "92.5" || got["geneA"].matchLenQlen != "490/500" {
		t.Errorf("geneA kept wrong hit (expected lowest Eval): %+v", got["geneA"])
	}
	if got["geneB"].percIdent != "98.0" || got["geneB"].matchLenQlen != "790/800" {
		t.Errorf("geneB failed Eval==0 Bitscore tie-break (expected first 950 bitscore): %+v", got["geneB"])
	}
}

func TestAnnotateSuperVcfFileMaxOverlapAndZeroOverlap(t *testing.T) {
	t.Run("picks transcript column when transcript overlap exceeds accidental gene match", func(t *testing.T) {
		dir := t.TempDir()
		inPath := filepath.Join(dir, "cohort.snpEff_EFF.tsv")
		content := strings.Join([]string{
			"CHROM\tPOS\tREF\tALT\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID",
			"chr1\t10\tA\tG\t\t",
			"chr1\t20\tA\tG\tNA\tNA",
			"chr1\t100\tA\tG\tG_ACCIDENTAL\tT1.1",
			"chr1\t200\tC\tT\tG2\tT2.1",
			"chr1\t300\tG\tA\tG3\tT3.1",
		}, "\n") + "\n"
		if err := os.WriteFile(inPath, []byte(content), 0644); err != nil {
			t.Fatal(err)
		}

		// 1 match on gene name vs 3 matches on transcript IDs (plus empty/NA keys ignored).
		prgMap := map[string]prgEntry{
			"":             {percIdent: "99.9", matchLenQlen: "1/1", eval: "0"},
			"NA":           {percIdent: "99.9", matchLenQlen: "1/1", eval: "0"},
			"G_ACCIDENTAL": {percIdent: "50.0", matchLenQlen: "100/200", eval: "1e-10"},
			"T1.1":         {percIdent: "91.0", matchLenQlen: "450/500", eval: "1e-90"},
			"T2.1":         {percIdent: "92.0", matchLenQlen: "460/500", eval: "1e-95"},
			"T3.1":         {percIdent: "93.0", matchLenQlen: "470/500", eval: "1e-99"},
		}

		outPath, err := annotateSuperVcfFile(inPath, nil, prgMap)
		if err != nil {
			t.Fatalf("annotateSuperVcfFile failed: %v", err)
		}
		raw, err := os.ReadFile(outPath)
		if err != nil {
			t.Fatal(err)
		}
		lines := strings.Split(strings.TrimSuffix(string(raw), "\n"), "\n")
		if len(lines) != 6 {
			t.Fatalf("expected 6 lines, got %d:\n%s", len(lines), raw)
		}
		// Intergenic empty row must remain NA (never matched against "" key).
		if !strings.HasSuffix(lines[1], "\tNA\tNA\tNA\tNA") {
			t.Errorf("empty gene row should be NA: %q", lines[1])
		}
		// Transcript T1.1 (91.0) must win over accidental G_ACCIDENTAL (50.0).
		if !strings.HasSuffix(lines[3], "\t91.0\t450/500\t1e-90\tNA") {
			t.Errorf("expected transcript lookup for row 3, got: %q", lines[3])
		}
		if !strings.HasSuffix(lines[5], "\t93.0\t470/500\t1e-99\tNA") {
			t.Errorf("expected transcript lookup for row 5, got: %q", lines[5])
		}
	})

	t.Run("zero overlap warns and emits NA instead of crashing", func(t *testing.T) {
		dir := t.TempDir()
		inPath := filepath.Join(dir, "targeted.snpEff_EFF.tsv")
		content := "CHROM\tPOS\tREF\tALT\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID\n" +
			"chr1\t100\tA\tG\tHOUSEKEEPING_1\tHOUSEKEEPING_1.1\n"
		if err := os.WriteFile(inPath, []byte(content), 0644); err != nil {
			t.Fatal(err)
		}

		prgMap := map[string]prgEntry{
			"R_GENE_99": {percIdent: "88.0", matchLenQlen: "400/500", eval: "1e-80"},
		}
		outPath, err := annotateSuperVcfFile(inPath, nil, prgMap)
		if err != nil {
			t.Fatalf("zero overlap should warn and emit NA, not fail: %v", err)
		}
		raw, _ := os.ReadFile(outPath)
		if !strings.Contains(string(raw), "HOUSEKEEPING_1.1\tNA\tNA\tNA\tNA\n") {
			t.Fatalf("expected NA PRG columns on zero overlap, got:\n%s", raw)
		}
	})
}

func TestAddPrgStandaloneStreaming(t *testing.T) {
	dir := t.TempDir()
	inPath := filepath.Join(dir, "sample.snpEff_EFF.tsv")
	prgPath := filepath.Join(dir, "prg.tsv")

	if err := os.WriteFile(inPath, []byte(
		"CHROM\tPOS\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID\n"+
			"chr1\t100\tG1\tG1.1\n"+
			"chr1\t200\tG2\tG2.1\n",
	), 0644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(prgPath, []byte(
		"QseqID\tQlen\tPercIdent\tLength\tEval\tBitscore\n"+
			"G1\t500\t88.5\t450\t1e-120\t600\n",
	), 0644); err != nil {
		t.Fatal(err)
	}

	outs, err := AddPrg([]string{inPath}, prgPath, false)
	if err != nil {
		t.Fatalf("AddPrg failed: %v", err)
	}
	if len(outs) != 1 {
		t.Fatalf("expected 1 output file, got %v", outs)
	}
	if _, err := os.Stat(outs[0] + ".tmp"); err == nil {
		t.Fatal("stale .tmp file left behind after AddPrg")
	}
	raw, _ := os.ReadFile(outs[0])
	lines := strings.Split(strings.TrimSuffix(string(raw), "\n"), "\n")
	if lines[0] != "CHROM\tPOS\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID\tPercIdent\tMATCH_LEN/QLEN\tEval" {
		t.Errorf("header = %q", lines[0])
	}
	if lines[1] != "chr1\t100\tG1\tG1.1\t88.5\t450/500\t1e-120" {
		t.Errorf("row1 = %q", lines[1])
	}
	if lines[2] != "chr1\t200\tG2\tG2.1\tNA\tNA\tNA" {
		t.Errorf("row2 = %q (missing PRG hit must be NA, not 0)", lines[2])
	}
}

func TestReadGeneDescriptionsHardened(t *testing.T) {
	dir := t.TempDir()

	// CRLF, comments, blank/trailing lines, optional header, multi-column text,
	// and duplicate gene IDs with distinct functional annotations.
	descPath := filepath.Join(dir, "desc.tsv")
	content := strings.Join([]string{
		"# functional annotation export",
		"",
		"gene_id\tdescription\tgo_terms",
		"G1\tNBS-LRR resistance protein\tGO:0006952",
		"G2\tKinase domain",
		"G2\tDefense response",
		"G2\tKinase domain",
		"G2\tNA",
		"  G3  \t  Transcription factor  ",
		"",
		"",
	}, "\r\n")
	if err := os.WriteFile(descPath, []byte(content), 0644); err != nil {
		t.Fatal(err)
	}

	got, err := readGeneDescriptions(descPath)
	if err != nil {
		t.Fatalf("readGeneDescriptions failed: %v", err)
	}
	if _, hasHdr := got["gene_id"]; hasHdr {
		t.Error("optional header row 'gene_id' should not be loaded as a gene key")
	}
	if got["G1"] != "NBS-LRR resistance protein; GO:0006952" {
		t.Errorf("G1 = %q, want multi-column text joined without tabs", got["G1"])
	}
	if got["G2"] != "Kinase domain; Defense response" {
		t.Errorf("G2 = %q, want distinct duplicate descriptions merged", got["G2"])
	}
	if got["G3"] != "Transcription factor" {
		t.Errorf("G3 = %q, want trimmed key and value", got["G3"])
	}

	// Empty / comment-only file must error cleanly.
	emptyPath := filepath.Join(dir, "empty.tsv")
	if err := os.WriteFile(emptyPath, []byte("# only comment\n\n"), 0644); err != nil {
		t.Fatal(err)
	}
	if _, err := readGeneDescriptions(emptyPath); err == nil {
		t.Fatal("expected error for description file with no entries")
	}

	// Non-blank malformed line must report line number.
	badPath := filepath.Join(dir, "bad.tsv")
	if err := os.WriteFile(badPath, []byte("G1\tgood\nmalformed_no_tab\n"), 0644); err != nil {
		t.Fatal(err)
	}
	if _, err := readGeneDescriptions(badPath); err == nil || !strings.Contains(err.Error(), "line 2") {
		t.Fatalf("expected line-numbered format error, got: %v", err)
	}
}

func TestAddDescriptionsStandaloneStandardizedHeaderAndStreaming(t *testing.T) {
	dir := t.TempDir()
	inPath := filepath.Join(dir, "sample.snpEff_EFF.tsv")
	descPath := filepath.Join(dir, "desc.tsv")

	if err := os.WriteFile(inPath, []byte(
		"CHROM\tPOS\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID\n"+
			"chr1\t100\tG1\tG1.1\n"+
			"chr1\t200\tG2\tG2.1\n",
	), 0644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(descPath, []byte(
		"gene_id\tdescription\n"+
			"G1.1\tDisease resistance protein\tIPR002182\n\n",
	), 0644); err != nil {
		t.Fatal(err)
	}

	outs, err := AddDescriptions([]string{inPath}, descPath, false)
	if err != nil {
		t.Fatalf("AddDescriptions failed: %v", err)
	}
	if len(outs) != 1 {
		t.Fatalf("expected 1 output file, got %v", outs)
	}
	if _, err := os.Stat(outs[0] + ".tmp"); err == nil {
		t.Fatal("stale .tmp file left behind after AddDescriptions")
	}
	raw, _ := os.ReadFile(outs[0])
	lines := strings.Split(strings.TrimSuffix(string(raw), "\n"), "\n")
	if lines[0] != "CHROM\tPOS\tSNPEFF_GENE_NAME\tSNPEFF_TRANSCRIPT_ID\tDescription" {
		t.Errorf("header = %q, want standardized Description column", lines[0])
	}
	if lines[1] != "chr1\t100\tG1\tG1.1\tDisease resistance protein; IPR002182" {
		t.Errorf("row1 = %q", lines[1])
	}
	if lines[2] != "chr1\t200\tG2\tG2.1\tNA" {
		t.Errorf("row2 = %q", lines[2])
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
