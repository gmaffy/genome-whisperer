/*
Copyright © 2026 Godwin Mafireyi (mafireyi@gmail.com)
*/
package cmd

import (
	"fmt"
	"strings"

	"github.com/gmaffy/genome-whisperer/annotation"
	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/gmaffy/genome-whisperer/variants"

	"github.com/fatih/color"
	"github.com/spf13/cobra"
)

type superVcfRunConfig struct {
	opts       variants.Options
	snpEffOpts annotation.SnpEffOptions
	ann        annotationInputs
	deps       []string
}

// noteBsaseqIgnored tells the user --bsaseq has no effect on commands that
// always write both super VCF tables, so old scripts keep working.
func noteBsaseqIgnored(cmd *cobra.Command) {
	if cmd.Flags().Changed("bsaseq") {
		color.Yellow("Note: --bsaseq is no longer needed here: %s always writes both super VCFs "+
			"(<stem>.snpEff_EFF_SUPER_VCF.tsv and <stem>.bsaseq.snpEff_EFF_SUPER_VCF.tsv).\n\n", cmd.Name())
	}
}

// snpEffOptions reads the shared Stage 3 snpEff flags from cmd.
func snpEffOptions(cmd *cobra.Command) (annotation.SnpEffOptions, error) {
	flags := cmd.Flags()

	bsaseq, err := flags.GetBool("bsaseq")
	if err != nil {
		return annotation.SnpEffOptions{}, err
	}
	verbose, err := flags.GetBool("verbose")
	if err != nil {
		return annotation.SnpEffOptions{}, err
	}
	skipVerify, err := flags.GetBool("skip-verification")
	if err != nil {
		return annotation.SnpEffOptions{}, err
	}
	threads, err := flags.GetInt("threads")
	if err != nil {
		return annotation.SnpEffOptions{}, err
	}
	noStats, err := flags.GetBool("no-snpeff-stats")
	if err != nil {
		return annotation.SnpEffOptions{}, err
	}
	canonical, err := flags.GetBool("canonical")
	if err != nil {
		return annotation.SnpEffOptions{}, err
	}
	udLen, err := flags.GetInt("up-down-stream-len")
	if err != nil {
		return annotation.SnpEffOptions{}, err
	}
	if udLen < 0 {
		return annotation.SnpEffOptions{}, fmt.Errorf("--up-down-stream-len must be >= 0, got %d", udLen)
	}

	return annotation.SnpEffOptions{
		BSAseq:          bsaseq,
		Verbose:         verbose,
		SkipVerify:      skipVerify,
		NoStats:         noStats,
		Canonical:       canonical,
		UpDownStreamLen: udLen,
		Threads:         threads,
	}, nil
}

// CreateSuperVcfCmd runs the whole variant calling pipeline and then annotates
// the result. It lives in cmd rather than in variants because composing the two
// packages is the CLI layer's job: keeping it here means variants stays about
// producing VCFs and does not grow a dependency on snpEff, gene descriptions and
// PRG parsing.
var CreateSuperVcfCmd = &cobra.Command{
	Use:   "CreateSuperVcf",
	Short: "Run variant calling end to end and annotate the result",
	Long: `CreateSuperVcf
        - Runs the full variant calling pipeline: gVCF creation, merging and hard filtering
        - Annotates the final VCF with snpEff (standard VCF ANN, parallelized across chromosomes when --threads > 1)
        - Adds gene descriptions (--gene-description-tsv) and PRG BLAST hits (--prg) when given
        - With --genomes-dir, finds the reference, the snpEff database (building it
          from the genome's standard GFF3, CDS and protein when it is not built),
          the gene descriptions and the PRG hits itself; flags given still win
        - Writes two super VCF tables beside the final VCF, every time:
            <stem>.snpEff_EFF_SUPER_VCF.tsv          genotypes (<sample>.GT)
            <stem>.bsaseq.snpEff_EFF_SUPER_VCF.tsv   genotypes plus <sample>.AD, .DP and .GQ
          snpEff runs once; the BSA-seq table is read back from its annotated VCF
        - Takes input from the standard data directory (--data-dir), a config file
          (--config) or explicit bam paths (--bam)

Hard filtering uses the default thresholds for the chosen caller (with optional
--light-filtering or --min-gq). Use VariantCalling followed by VariantAnnotation
if you need to tune individual SNP/INDEL annotation cutoffs.`,
	Example: `  # Standard data directory: reference, database, PRG hits and descriptions from --genomes-dir
  genome-whisperer CreateSuperVcf --data-dir /data --species squash --ref-version v1.1 \
      --genomes-dir /genomes

  # With gene descriptions, from a config file
  genome-whisperer CreateSuperVcf --config config.txt --species squash --ref-version v1.1 \
      --database squash_v1.1 --prg SQUASHV1.1_PRG_TOP_HITS.txt \
      --gene-description-tsv desc.tsv`,
	RunE: func(cmd *cobra.Command, args []string) error {
		rc, err := parseCreateSuperVcfFlags(cmd)
		if err != nil {
			return err
		}
		noteBsaseqIgnored(cmd)

		// ---------------------------------- Check dependencies ---------------------------------- //
		if depErr := utils.CheckDeps(rc.deps); depErr != nil {
			return fmt.Errorf("dependency check failed: %w", depErr)
		}

		// Build the snpEff database first when it came from --genomes-dir and is
		// not built yet, then validate and preload the annotation inputs, so a
		// missing database or a malformed --prg / --gene-description-tsv fails
		// immediately rather than after variant calling.
		if err := rc.ann.ensureDB(); err != nil {
			return err
		}
		annInputs, err := annotation.PrepareSuperVcfInputs(rc.ann.db, rc.ann.desc, rc.ann.prg)
		if err != nil {
			return fmt.Errorf("annotation preflight failed: %w", err)
		}

		if rc.opts.GPU, err = resolveGPU(cmd); err != nil {
			return err
		}

		// -------------------------------- Variant calling -------------------------------------- //
		finalVCF, err := variants.RunPipeline(rc.opts)
		if err != nil {
			return err
		}
		if finalVCF == "" {
			return fmt.Errorf("no VCF was produced, nothing to annotate")
		}

		// ----------------------------------- Annotation ---------------------------------------- //
		color.Cyan("\n=============================== ANNOTATION ===============================\n\n")

		superVcfs, aErr := annotation.CreateSuperVcfWithInputs([]string{finalVCF}, rc.snpEffOpts, annInputs)
		if aErr != nil {
			return fmt.Errorf("annotating %s: %w", finalVCF, aErr)
		}

		color.Green("Super VCF(s) created: %v\n", superVcfs)
		return nil
	},
}

func parseCreateSuperVcfFlags(cmd *cobra.Command) (superVcfRunConfig, error) {
	opts, err := variantOptions(cmd)
	if err != nil {
		return superVcfRunConfig{}, err
	}
	if opts.NoMerging {
		return superVcfRunConfig{}, fmt.Errorf("--no-merging cannot be used with CreateSuperVcf: annotation requires a merged VCF (use CreateGvcfs instead)")
	}

	flags := cmd.Flags()
	ann, err := resolveAnnotationInputs(cmd, opts.Species, opts.RefVer, true)
	if err != nil {
		return superVcfRunConfig{}, err
	}

	snpOpts, err := snpEffOptions(cmd)
	if err != nil {
		return superVcfRunConfig{}, err
	}

	bqsr, err := flags.GetBool("bqsr")
	if err != nil {
		return superVcfRunConfig{}, err
	}
	opts.NoBqsr = !bqsr

	lightFilter, err := flags.GetBool("light-filtering")
	if err != nil {
		return superVcfRunConfig{}, err
	}
	minGQ, err := flags.GetInt("min-gq")
	if err != nil {
		return superVcfRunConfig{}, err
	}
	if flags.Changed("min-gq") && minGQ <= 0 {
		return superVcfRunConfig{}, fmt.Errorf("--min-gq must be greater than 0, got %d", minGQ)
	}

	hf := variants.DefaultHardFilterConfig()
	hf.LightFilter = lightFilter
	opts.HardFilter = hf
	opts.MinGQ = minGQ
	opts.StrictCompleteness = true

	deps, err := createSuperVcfDepsFor(opts.Caller, opts.Merger, opts.SkipVerification)
	if err != nil {
		return superVcfRunConfig{}, err
	}

	return superVcfRunConfig{
		opts:       opts,
		snpEffOpts: snpOpts,
		ann:        ann,
		deps:       deps,
	}, nil
}

// createSuperVcfDeps returns the external binaries CreateSuperVcf requires for
// the given caller/merger combination with input verification enabled.
func createSuperVcfDeps(caller, merger string) ([]string, error) {
	return createSuperVcfDepsFor(caller, merger, false)
}

// createSuperVcfDepsFor returns the external binaries CreateSuperVcf requires
// for the given caller/merger combination. Annotation table extraction is pure Go
// (no gatk VariantsToTable), so gatk is only required when calling or merging
// with gatk. samtools is required whenever BAM/CRAM verification is active.
func createSuperVcfDepsFor(caller, merger string, skipVerification bool) ([]string, error) {
	caller = strings.ToLower(strings.TrimSpace(caller))
	merger = strings.ToLower(strings.TrimSpace(merger))

	deps := []string{"bcftools", "tabix", "snpEff", "java"}
	if !skipVerification {
		deps = append(deps, "samtools")
	}

	switch caller {
	case "gatk":
		deps = append(deps, "gatk")
		if merger != "gatk" && merger != "glnexus" {
			return nil, fmt.Errorf("merger must be gatk or glnexus, got %q", merger)
		}
	case "deepvariant":
		deps = append(deps, "docker")
		if merger != "glnexus" {
			return nil, fmt.Errorf("use glnexus as the merger when the caller is deepvariant, got %q", merger)
		}
	default:
		return nil, fmt.Errorf("caller must be gatk or deepvariant, got %q", caller)
	}
	if merger == "glnexus" {
		deps = append(deps, "glnexus_cli")
	}
	return deps, nil
}

func init() {
	rootCmd.AddCommand(CreateSuperVcfCmd)
	CreateSuperVcfCmd.Flags().SortFlags = false
	CreateSuperVcfCmd.Flags().Bool("bqsr", true, "Run base quality score recalibration")
	CreateSuperVcfCmd.Flags().Bool("light-filtering", false, "Apply the relaxed (light) filter thresholds")
	CreateSuperVcfCmd.Flags().Int("min-gq", 20, "DeepVariant: minimum genotype quality in at least one sample")
}
