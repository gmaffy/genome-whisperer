/*
Copyright © 2026 Godwin Mafireyi <mafireyi@gmail.com>
*/
package cmd

import (
	"fmt"
	"os"

	"github.com/gmaffy/genome-whisperer/annotation"
	"github.com/spf13/cobra"
)

// AddGeneDescriptionsCmd appends functional gene descriptions to snpEff TSV or
// VCF files.
var AddGeneDescriptionsCmd = &cobra.Command{
	Use:   "AddGeneDescriptions",
	Short: "Add gene descriptions to a VCF or snpEff table",
	Long: `Add functional gene descriptions to a VCF or snpEff table using a tab-separated file (gene_id<TAB>description).

With --genomes-dir, --species and --ref-version the file is the genome's
<species>_<ref-version>_gene_descriptions.txt; --gene-description-tsv still wins.`,
	Example: `  # Add a Description column to a snpEff table
  genome-whisperer AddGeneDescriptions -V joint.snpEff_EFF.tsv --gene-description-tsv desc.tsv`,
	RunE: func(cmd *cobra.Command, args []string) error {
		vcfs, err := cmd.Flags().GetStringSlice("variant")
		if err != nil {
			return fmt.Errorf("reading variant: %w", err)
		}
		descFile, err := cmd.Flags().GetString("gene-description-tsv")
		if err != nil {
			return fmt.Errorf("reading gene-description-tsv: %w", err)
		}
		bsaseq, err := cmd.Flags().GetBool("bsaseq")
		if err != nil {
			return fmt.Errorf("reading bsaseq: %w", err)
		}
		species, err := cmd.Flags().GetString("species")
		if err != nil {
			return err
		}
		refVer, err := cmd.Flags().GetString("ref-version")
		if err != nil {
			return err
		}
		g, err := genomeFiles(cmd, species, refVer)
		if err != nil {
			return err
		}
		if g != nil {
			descFile = pickFile(descFile, g.GeneDesc, "gene descriptions")
		}
		if descFile == "" {
			return fmt.Errorf("provide a gene description TSV with --gene-description-tsv, or --genomes-dir with --species and --ref-version")
		}
		if _, err := os.Stat(descFile); err != nil {
			return fmt.Errorf("gene description file %s is not readable: %w", descFile, err)
		}
		if len(vcfs) == 0 {
			return fmt.Errorf("provide at least one variant file with --variant")
		}
		for _, v := range vcfs {
			if _, err := os.Stat(v); err != nil {
				return fmt.Errorf("variant file %s is not readable: %w", v, err)
			}
		}

		if _, err := annotation.AddDescriptions(vcfs, descFile, bsaseq); err != nil {
			return err
		}
		return nil
	},
}

func init() {
	rootCmd.AddCommand(AddGeneDescriptionsCmd)
	AddGeneDescriptionsCmd.Flags().SortFlags = false
	AddGeneDescriptionsCmd.Flags().StringSliceP("variant", "V", []string{}, "Path to a VCF/variant file (repeatable)")
	if err := AddGeneDescriptionsCmd.MarkFlagRequired("variant"); err != nil {
		return
	}
}
