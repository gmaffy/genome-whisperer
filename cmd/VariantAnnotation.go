/*
Copyright © 2025 Godwin Mafireyi (mafireyi@gmail.com)
*/
package cmd

import (
	"fmt"
	"os"

	"github.com/gmaffy/genome-whisperer/annotation"
	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/spf13/cobra"
)

// VariantAnnotationCmd annotates one or more VCFs with snpEff and appends
// optional PRG BLAST hits and functional gene descriptions.
var VariantAnnotationCmd = &cobra.Command{
	Use:   "VariantAnnotation",
	Short: "Annotation of variants using snpEff",
	Long: `Annotation of variants using snpEff, with optional PRG BLAST hits and gene descriptions.

Writes two super VCF tables for each input VCF, every time:
    <stem>.snpEff_EFF_SUPER_VCF.tsv          genotypes (<sample>.GT)
    <stem>.bsaseq.snpEff_EFF_SUPER_VCF.tsv   genotypes plus <sample>.AD, .DP and .GQ
snpEff runs once; the BSA-seq table is read back from its annotated VCF.

With --genomes-dir, --species and --ref-version, the snpEff database (built
when it is not yet), the gene descriptions and the PRG hits are found in the
genome directory; flags given still win.`,
	Example: `  # Database, PRG hits and descriptions from the genome directory
  genome-whisperer VariantAnnotation -V joint.filtered.vcf.gz --genomes-dir /genomes \
      --species squash --ref-version v1.1

  genome-whisperer VariantAnnotation -V joint.filtered.vcf.gz --database squash_v1.1 \
      --prg SQUASHV1.1_PRG_TOP_HITS.txt

  # Several VCFs, with gene descriptions
  genome-whisperer VariantAnnotation -V chr1.vcf.gz -V chr2.vcf.gz --database squash_v1.1 \
      --prg SQUASHV1.1_PRG_TOP_HITS.txt --gene-description-tsv desc.tsv`,
	RunE: func(cmd *cobra.Command, args []string) error {
		vcfs, err := cmd.Flags().GetStringSlice("variant")
		if err != nil {
			return err
		}
		if len(vcfs) == 0 {
			return fmt.Errorf("provide at least one VCF file with --variant")
		}
		for _, v := range vcfs {
			if _, sErr := os.Stat(v); sErr != nil {
				return fmt.Errorf("variant file %s is not readable: %w", v, sErr)
			}
		}

		species, err := cmd.Flags().GetString("species")
		if err != nil {
			return err
		}
		refVer, err := cmd.Flags().GetString("ref-version")
		if err != nil {
			return err
		}
		ann, err := resolveAnnotationInputs(cmd, species, refVer, true)
		if err != nil {
			return err
		}
		snpOpts, err := snpEffOptions(cmd)
		if err != nil {
			return err
		}
		noteBsaseqIgnored(cmd)

		if depErr := utils.CheckDeps([]string{"snpEff", "java", "bcftools", "tabix"}); depErr != nil {
			return fmt.Errorf("dependency check failed: %w", depErr)
		}

		if err := ann.ensureDB(); err != nil {
			return err
		}
		inputs, err := annotation.PrepareSuperVcfInputs(ann.db, ann.desc, ann.prg)
		if err != nil {
			return fmt.Errorf("annotation preflight failed: %w", err)
		}

		superVcfs, err := annotation.CreateSuperVcfWithInputs(vcfs, snpOpts, inputs)
		if err != nil {
			return err
		}
		fmt.Printf("SUPER VCFS created: %v\n---------------------\n\n", superVcfs)
		return nil
	},
}

func init() {
	rootCmd.AddCommand(VariantAnnotationCmd)
	VariantAnnotationCmd.Flags().SortFlags = false
	VariantAnnotationCmd.Flags().StringSliceP("variant", "V", []string{}, "Path to a VCF/variant file (repeatable)")
	if err := VariantAnnotationCmd.MarkFlagRequired("variant"); err != nil {
		return
	}
}
