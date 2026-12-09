/*
Copyright © 2025 NAME HERE <EMAIL ADDRESS>
*/
package cmd

import (
	"fmt"
	"os"

	"github.com/gmaffy/genome-whisperer/annotation"
	"github.com/gmaffy/genome-whisperer/utils"

	"github.com/spf13/cobra"
)

// CreateSnpEffDBCmd represents the CreateSnpEffDB command
var CreateSnpEffDBCmd = &cobra.Command{
	Use:   "CreateSnpEffDB",
	Short: "Creates a snpEff database from a reference genome, protein fasta, cds fasta and gff3 file.",
	Long: `Creates a snpEff database from a reference genome, protein fasta, cds fasta and gff3 file.

The source files are never modified. When the GFF3 is staged into the snpEff
data directory, Parent= values are pointed at the names snpEff gives genes and
transcripts (gene_id / transcript_id when present, else ID), which Ensembl and
NCBI GFF3s need. CDS and protein records are renamed to those transcript names,
resolving Phytozome ID= keys, GWH accessions, transcript:/mRNA:/rna- prefixes,
NCBI protein_id (cds_from_genomic and protein.faa) and records named by the
gene ID of a single-transcript gene.

The database is named <species><ref-version>. With --genomes-dir, --species
and --ref-version, the reference, GFF3, CDS and protein are the genome's
standard files (see scripts/standardise-annotation.py) and the database is
named from its directory names; any file flag given still wins.`,

	// RunE, not Run: a returned error makes cobra exit non-zero. With Run the
	// command printed build failures and still exited 0, so a caller checking $?
	// carried on as though the database existed.
	Example: `  genome-whisperer CreateSnpEffDB --reference genome.fa --gff genes.gff3 --protein proteins.fa \
      --cds cds.fa --species squash --ref-version v1.1

  # Every input from the genome directory: <genomes>/squash/v1.1/
  genome-whisperer CreateSnpEffDB --genomes-dir /genomes --species squash --ref-version v1.1

  # Inputs from the config file (Reference, gff, proteins, cds)
  genome-whisperer CreateSnpEffDB --config config.txt --species squash --ref-version v1.1`,
	RunE: func(cmd *cobra.Command, args []string) error {
		if err := utils.CheckDeps([]string{"gatk", "snpEff", "java"}); err != nil {
			return fmt.Errorf("dependency check failed: %w", err)
		}

		flags := cmd.Flags()
		refFile, err := flags.GetString("reference")
		if err != nil {
			return err
		}
		protein, err := flags.GetString("protein")
		if err != nil {
			return err
		}
		cds, err := flags.GetString("cds")
		if err != nil {
			return err
		}
		gff, err := flags.GetString("gff")
		if err != nil {
			return err
		}
		species, err := flags.GetString("species")
		if err != nil {
			return err
		}
		version, err := flags.GetString("ref-version")
		if err != nil {
			return err
		}
		config, err := cmd.Flags().GetString("config")
		if err != nil {
			return err
		}

		if config != "" {
			if _, sErr := os.Stat(config); sErr != nil {
				return fmt.Errorf("config file %s is not readable: %w", config, sErr)
			}
			return annotation.CreateCustomDbFromConfig(config, species, version)
		}

		// With --genomes-dir every input not given comes from the genome
		// directory, and the database is named from the directory names, so
		// it is the one the annotation commands look up.
		g, err := genomeFiles(cmd, species, version)
		if err != nil {
			return err
		}
		if g != nil {
			refFile = pickFile(refFile, g.Reference, "reference")
			protein = pickFile(protein, g.Protein, "protein FASTA")
			cds = pickFile(cds, g.CDS, "CDS FASTA")
			gff = pickFile(gff, g.GFF, "GFF3")
			species, version = g.Species, g.Version
		}

		for _, f := range []struct{ flag, path string }{
			{"--reference", refFile},
			{"--protein", protein},
			{"--cds", cds},
			{"--gff", gff},
		} {
			if f.path == "" {
				return fmt.Errorf("%s is required, or --genomes-dir with --species and --ref-version", f.flag)
			}
			if _, sErr := os.Stat(f.path); sErr != nil {
				return fmt.Errorf("%s file %s is not readable: %w", f.flag, f.path, sErr)
			}
		}
		if species == "" {
			return fmt.Errorf("please provide a species name with --species")
		}
		if version == "" {
			return fmt.Errorf("please provide the reference version with --ref-version")
		}

		return annotation.CreateCustomDb(refFile, protein, cds, species, gff, version)
	},
}

func init() {
	rootCmd.AddCommand(CreateSnpEffDBCmd)
	CreateSnpEffDBCmd.Flags().SortFlags = false
	CreateSnpEffDBCmd.Flags().String("cds", "", "Path to the CDS FASTA")
	// --protein and --ref-version are persistent flags on the root command:
	// GetProtPrgTopHits needs both too.
}
