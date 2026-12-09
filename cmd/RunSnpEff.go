/*
Copyright © 2026 Godwin Mafireyi (mafireyi@gmail.com)
*/
package cmd

import (
	"fmt"
	"os"

	"github.com/gmaffy/genome-whisperer/annotation"
	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/spf13/cobra"
)

// RunSnpEffCmd annotates one or more VCFs with snpEff and streams them into
// indexed BGZF VCFs and split annotation TSVs.
var RunSnpEffCmd = &cobra.Command{
	Use:   "RunSnpEff",
	Short: "Annotation of variants using snpEff",
	Long: `Annotation of variants using snpEff. Outputs an indexed BGZF VCF and a split annotation TSV.

With --genomes-dir, --species and --ref-version the snpEff database is
<species><ref-version>, built from the genome's standard files when it is not
built yet; --database still wins.`,
	Example: `  genome-whisperer RunSnpEff -V joint.vcf.gz --database squash_v1.1

  # Database from the genome directory
  genome-whisperer RunSnpEff -V joint.vcf.gz --genomes-dir /genomes --species squash --ref-version v1.1

  # Keep AD/DP/GQ columns for BSA-seq
  genome-whisperer RunSnpEff -V joint.vcf.gz --database squash_v1.1 --bsaseq`,
	RunE: func(cmd *cobra.Command, args []string) error {
		vcfs, err := cmd.Flags().GetStringSlice("variant")
		if err != nil {
			return err
		}
		species, err := cmd.Flags().GetString("species")
		if err != nil {
			return err
		}
		refVer, err := cmd.Flags().GetString("ref-version")
		if err != nil {
			return err
		}
		ann, err := resolveAnnotationInputs(cmd, species, refVer, false)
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

		snpOpts, err := snpEffOptions(cmd)
		if err != nil {
			return err
		}

		if depErr := utils.CheckDeps([]string{"snpEff", "java", "bcftools", "tabix"}); depErr != nil {
			return fmt.Errorf("dependency check failed: %w", depErr)
		}

		if err := ann.ensureDB(); err != nil {
			return err
		}
		snpEffTsvFiles, snpEffVcfFiles, err := annotation.RunSnpEffWithOptions(vcfs, ann.db, snpOpts)
		if err != nil {
			return err
		}
		fmt.Printf("snpEff VCFs created: %v\n---------------------\nTSV files created: %v\n------------------\n",
			snpEffVcfFiles, snpEffTsvFiles)
		return nil
	},
}

func init() {
	rootCmd.AddCommand(RunSnpEffCmd)
	RunSnpEffCmd.Flags().SortFlags = false
	RunSnpEffCmd.Flags().StringSliceP("variant", "V", []string{}, "Path to a VCF/variant file (repeatable)")
	if err := RunSnpEffCmd.MarkFlagRequired("variant"); err != nil {
		return
	}
}
