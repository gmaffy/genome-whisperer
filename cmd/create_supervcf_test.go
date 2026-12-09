package cmd

import (
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/gmaffy/genome-whisperer/variants"
	"github.com/spf13/pflag"
)

func resetSuperVcfFlags(t *testing.T) {
	t.Helper()
	resetSet := func(fs *pflag.FlagSet) {
		fs.VisitAll(func(f *pflag.Flag) {
			if sliceVal, ok := f.Value.(pflag.SliceValue); ok {
				_ = sliceVal.Replace(nil)
			} else {
				_ = f.Value.Set(f.DefValue)
			}
			f.Changed = false
		})
	}
	resetSet(rootCmd.PersistentFlags())
	resetSet(CreateSuperVcfCmd.LocalNonPersistentFlags())
	t.Cleanup(func() {
		resetSet(rootCmd.PersistentFlags())
		resetSet(CreateSuperVcfCmd.LocalNonPersistentFlags())
	})
}

func parseSuperVcfArgs(t *testing.T, args ...string) (superVcfRunConfig, error) {
	t.Helper()
	resetSuperVcfFlags(t)
	if err := CreateSuperVcfCmd.ParseFlags(args); err != nil {
		return superVcfRunConfig{}, err
	}
	return parseCreateSuperVcfFlags(CreateSuperVcfCmd)
}

func TestCreateSuperVcfDeps(t *testing.T) {
	t.Run("deepvariant requires docker, glnexus_cli and samtools (no gatk)", func(t *testing.T) {
		deps, err := createSuperVcfDeps("deepvariant", "glnexus")
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		for _, want := range []string{"bcftools", "tabix", "snpEff", "java", "samtools", "docker", "glnexus_cli"} {
			if !slices.Contains(deps, want) {
				t.Errorf("deps %v missing %q", deps, want)
			}
		}
		if slices.Contains(deps, "gatk") {
			t.Errorf("deepvariant/glnexus must not require gatk now that table extraction is pure Go, got %v", deps)
		}
		if slices.Contains(deps, "bgzip") {
			t.Errorf("glnexus merger pipes to bcftools view -O z and does not require bgzip, got %v", deps)
		}
	})

	t.Run("skip-verification omits samtools", func(t *testing.T) {
		deps, err := createSuperVcfDepsFor("gatk", "gatk", true)
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		if slices.Contains(deps, "samtools") {
			t.Errorf("expected samtools omitted when skipVerification=true, got %v", deps)
		}
	})

	t.Run("gatk with gatk merger", func(t *testing.T) {
		deps, err := createSuperVcfDeps("gatk", "gatk")
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		for _, want := range []string{"bcftools", "tabix", "snpEff", "java", "gatk", "samtools"} {
			if !slices.Contains(deps, want) {
				t.Errorf("deps %v missing %q", deps, want)
			}
		}
		if slices.Contains(deps, "docker") || slices.Contains(deps, "glnexus_cli") {
			t.Errorf("unexpected extra deps for gatk/gatk: %v", deps)
		}
	})

	t.Run("gatk with glnexus merger and case-insensitive inputs", func(t *testing.T) {
		deps, err := createSuperVcfDeps("GATK", "GLNexus")
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		for _, want := range []string{"gatk", "glnexus_cli"} {
			if !slices.Contains(deps, want) {
				t.Errorf("deps %v missing %q", deps, want)
			}
		}
	})

	t.Run("gatk rejects invalid merger", func(t *testing.T) {
		if _, err := createSuperVcfDeps("gatk", "glnexs"); err == nil {
			t.Fatal("expected error when gatk uses invalid merger")
		}
	})

	t.Run("deepvariant rejects non-glnexus merger", func(t *testing.T) {
		if _, err := createSuperVcfDeps("deepvariant", "gatk"); err == nil {
			t.Fatal("expected error when deepvariant uses gatk merger")
		}
	})

	t.Run("invalid caller rejected", func(t *testing.T) {
		if _, err := createSuperVcfDeps("bogus", "gatk"); err == nil {
			t.Fatal("expected error for unknown caller")
		}
	})
}

func TestParseCreateSuperVcfFlagsStage0Validation(t *testing.T) {
	t.Run("rejects --no-merging up front", func(t *testing.T) {
		_, err := parseSuperVcfArgs(t, "--database", "squash_v1.1", "--no-merging")
		if err == nil || !strings.Contains(err.Error(), "--no-merging") {
			t.Fatalf("expected --no-merging error, got: %v", err)
		}
	})

	t.Run("rejects missing --database", func(t *testing.T) {
		_, err := parseSuperVcfArgs(t)
		if err == nil || !strings.Contains(err.Error(), "--database") {
			t.Fatalf("expected --database error, got: %v", err)
		}
	})

	t.Run("rejects non-positive --min-gq", func(t *testing.T) {
		_, err := parseSuperVcfArgs(t, "--database", "squash_v1.1", "--min-gq", "0")
		if err == nil || !strings.Contains(err.Error(), "--min-gq") {
			t.Fatalf("expected --min-gq error, got: %v", err)
		}
	})

	t.Run("rejects negative --up-down-stream-len", func(t *testing.T) {
		_, err := parseSuperVcfArgs(t, "--database", "squash_v1.1", "--up-down-stream-len", "-10")
		if err == nil || !strings.Contains(err.Error(), "--up-down-stream-len") {
			t.Fatalf("expected --up-down-stream-len error, got: %v", err)
		}
	})

	t.Run("wires snpEff options into SnpEffOptions", func(t *testing.T) {
		rc, err := parseSuperVcfArgs(t,
			"--database", "squash_v1.1",
			"--no-snpeff-stats",
			"--canonical",
			"--up-down-stream-len", "2000",
			"--threads", "6",
			"--verbose",
			"--bsaseq",
		)
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		if !rc.snpEffOpts.NoStats || !rc.snpEffOpts.Canonical || rc.snpEffOpts.UpDownStreamLen != 2000 {
			t.Errorf("unexpected snpEff options: %+v", rc.snpEffOpts)
		}
		if rc.snpEffOpts.Threads != 6 || !rc.snpEffOpts.Verbose || !rc.snpEffOpts.BSAseq {
			t.Errorf("expected threads/verbose/bsaseq propagated, got %+v", rc.snpEffOpts)
		}
	})

	t.Run("sibling annotation commands use RunE", func(t *testing.T) {
		if RunSnpEffCmd.RunE == nil || RunSnpEffCmd.Run != nil {
			t.Error("RunSnpEffCmd should use RunE instead of Run")
		}
		if VariantAnnotationCmd.RunE == nil || VariantAnnotationCmd.Run != nil {
			t.Error("VariantAnnotationCmd should use RunE instead of Run")
		}
		if AddGeneDescriptionsCmd.RunE == nil || AddGeneDescriptionsCmd.Run != nil {
			t.Error("AddGeneDescriptionsCmd should use RunE instead of Run")
		}
	})

	t.Run("wires bqsr, light-filtering, min-gq and DefaultHardFilterConfig", func(t *testing.T) {
		rc, err := parseSuperVcfArgs(t,
			"--database", "squash_v1.1",
			"--caller", "DeepVariant",
			"--merger", "GLNexus",
			"--bqsr=false",
			"--light-filtering",
			"--min-gq", "35",
			"--skip-verification",
		)
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		if rc.opts.Caller != "deepvariant" || rc.opts.Merger != "glnexus" {
			t.Errorf("expected normalized caller/merger, got %q / %q", rc.opts.Caller, rc.opts.Merger)
		}
		if !rc.opts.NoBqsr {
			t.Error("expected NoBqsr=true when --bqsr=false")
		}
		if !rc.opts.HardFilter.LightFilter {
			t.Error("expected LightFilter=true")
		}
		if rc.opts.MinGQ != 35 {
			t.Errorf("expected MinGQ=35, got %d", rc.opts.MinGQ)
		}
		wantHF := variants.DefaultHardFilterConfig()
		wantHF.LightFilter = true
		if rc.opts.HardFilter != wantHF {
			t.Errorf("HardFilter = %+v, want %+v", rc.opts.HardFilter, wantHF)
		}
		if !rc.opts.StrictCompleteness {
			t.Error("expected StrictCompleteness=true for CreateSuperVcf")
		}
		if slices.Contains(rc.deps, "samtools") {
			t.Errorf("expected samtools omitted under --skip-verification, got %v", rc.deps)
		}
	})

	t.Run("loads --config Species and Version before resolving --genomes-dir", func(t *testing.T) {
		tmp := t.TempDir()

		// Create prepared genome layout: <genomesDir>/squash/v1.1/assembly/{ref.fa,ref.dict}
		genomesDir := filepath.Join(tmp, "genomes")
		asmDir := filepath.Join(genomesDir, "squash", "v1.1", "assembly")
		if err := os.MkdirAll(asmDir, 0755); err != nil {
			t.Fatal(err)
		}
		refFa := filepath.Join(asmDir, "ref.fa")
		if err := os.WriteFile(refFa, []byte(">chr1\nACGT\n"), 0644); err != nil {
			t.Fatal(err)
		}
		if err := os.WriteFile(filepath.Join(asmDir, "ref.dict"), []byte("@SQ\tSN:chr1\tLN:4\n"), 0644); err != nil {
			t.Fatal(err)
		}

		cfgPath := filepath.Join(tmp, "config.txt")
		outDir := filepath.Join(tmp, "out")
		cfgContent := strings.Join([]string{
			"Species: squash",
			"Version: v1.1",
			"OutputDir: " + outDir,
			"bam: s1.bqsr.cram",
		}, "\n") + "\n"
		if err := os.WriteFile(cfgPath, []byte(cfgContent), 0644); err != nil {
			t.Fatal(err)
		}

		rc, err := parseSuperVcfArgs(t,
			"--config", cfgPath,
			"--genomes-dir", genomesDir,
			"--database", "squash_v1.1",
		)
		if err != nil {
			t.Fatalf("expected --config + --genomes-dir to resolve cleanly, got: %v", err)
		}
		if rc.opts.Species != "squash" {
			t.Errorf("Species = %q, want squash", rc.opts.Species)
		}
		if rc.opts.RefVer != "v1.1" {
			t.Errorf("RefVer = %q, want v1.1", rc.opts.RefVer)
		}
		if rc.opts.RefFasta != refFa {
			t.Errorf("RefFasta = %q, want %q", rc.opts.RefFasta, refFa)
		}
		if rc.opts.OutDir != outDir {
			t.Errorf("OutDir = %q, want %q", rc.opts.OutDir, outDir)
		}
		if !slices.Equal(rc.opts.Bams, []string{"s1.bqsr.cram"}) {
			t.Errorf("Bams = %v, want [s1.bqsr.cram]", rc.opts.Bams)
		}
	})
}

// writeGenome lays out <root>/squash/v1.1 with a reference and the given
// annotation files, and returns root.
func writeGenome(t *testing.T, annotationFiles ...string) string {
	t.Helper()
	root := t.TempDir()
	g := filepath.Join(root, "squash", "v1.1")
	for _, f := range append([]string{"assembly/ref.fa", "assembly/ref.dict"}, prefixAll("annotation/", annotationFiles)...) {
		p := filepath.Join(g, f)
		if err := os.MkdirAll(filepath.Dir(p), 0o755); err != nil {
			t.Fatal(err)
		}
		if err := os.WriteFile(p, []byte(">c\nA\n"), 0o644); err != nil {
			t.Fatal(err)
		}
	}
	return root
}

func prefixAll(prefix string, names []string) []string {
	out := make([]string, len(names))
	for i, n := range names {
		out[i] = prefix + n
	}
	return out
}

func TestCreateSuperVcfFindsAnnotationInputs(t *testing.T) {
	t.Run("database, descriptions and PRG hits from --genomes-dir", func(t *testing.T) {
		root := writeGenome(t, "squash_v1.1_gene_descriptions.txt", "SQUASHV1.1_PRG_TOP_HITS.txt")
		rc, err := parseSuperVcfArgs(t, "--genomes-dir", root, "--species", "Squash", "--ref-version", "V1.1", "--skip-verification")
		if err != nil {
			t.Fatal(err)
		}
		ann := filepath.Join(root, "squash", "v1.1", "annotation")
		if rc.ann.db != "squashv1.1" {
			t.Errorf("db = %q, want squashv1.1", rc.ann.db)
		}
		if rc.ann.buildFrom == nil {
			t.Error("a looked-up database should be built when missing")
		}
		if rc.ann.desc != filepath.Join(ann, "squash_v1.1_gene_descriptions.txt") {
			t.Errorf("desc = %q", rc.ann.desc)
		}
		if rc.ann.prg != filepath.Join(ann, "SQUASHV1.1_PRG_TOP_HITS.txt") {
			t.Errorf("prg = %q", rc.ann.prg)
		}
	})

	t.Run("flags given win, and a given database is never built", func(t *testing.T) {
		root := writeGenome(t, "squash_v1.1_gene_descriptions.txt", "SQUASHV1.1_PRG_TOP_HITS.txt")
		rc, err := parseSuperVcfArgs(t, "--genomes-dir", root, "--species", "squash", "--ref-version", "v1.1",
			"--database", "mydb", "--prg", "my_prg.txt", "--gene-description-tsv", "my_desc.txt", "--skip-verification")
		if err != nil {
			t.Fatal(err)
		}
		if rc.ann.db != "mydb" || rc.ann.prg != "my_prg.txt" || rc.ann.desc != "my_desc.txt" || rc.ann.buildFrom != nil {
			t.Errorf("flags should win: %+v", rc.ann)
		}
	})

	t.Run("missing PRG and descriptions are skipped", func(t *testing.T) {
		root := writeGenome(t)
		rc, err := parseSuperVcfArgs(t, "--genomes-dir", root, "--species", "squash", "--ref-version", "v1.1", "--skip-verification")
		if err != nil {
			t.Fatal(err)
		}
		if rc.ann.prg != "" || rc.ann.desc != "" || rc.ann.db != "squashv1.1" {
			t.Errorf("got %+v", rc.ann)
		}
	})

	t.Run("building needs the standard GFF3, CDS and protein", func(t *testing.T) {
		root := writeGenome(t, "squash_v1.1_genes.gff3.gz")
		rc, err := parseSuperVcfArgs(t, "--genomes-dir", root, "--species", "squash", "--ref-version", "v1.1", "--skip-verification")
		if err != nil {
			t.Fatal(err)
		}
		err = rc.ann.ensureDB()
		if err == nil || !strings.Contains(err.Error(), "squash_v1.1_cds.fasta.gz") || !strings.Contains(err.Error(), "squash_v1.1_protein.fasta.gz") {
			t.Errorf("ensureDB error = %v, want it to name the missing CDS and protein", err)
		}
	})
}
