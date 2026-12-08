/*
Copyright © 2025 NAME HERE <EMAIL ADDRESS>
*/
package cmd

import (
	"log"

	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/spf13/cobra"
)

// PrepareFastaFileCmd represents the PrepareFastaFile command
var PrepareFastaFileCmd = &cobra.Command{
	Use:   "PrepareFastaFile",
	Short: "Indexes a reference for samtools, GATK, BLAST and every installed aligner",
	Long: `genome-whisperer PrepareFastaFile --reference <reference fasta file> [--threads N]

Prepares a reference for every stage of genome-whisperer:

  samtools faidx                 .fai (and .gzi for a bgzipped reference)
  gatk CreateSequenceDictionary  .dict
  bwa index                      .amb .ann .bwt .pac .sa      (bwa-mem, and GPU fq2bam)
  bwa-mem2 index                 .0123 .bwt.2bit.64 ...       (bwa-mem2)
  bowtie2-build                  .1.bt2 ... .rev.2.bt2        (bowtie2)
  pbmm2 index --preset HIFI      .HIFI.mmi                    (pbmm2: SUBREAD, CCS, HIFI)
  makeblastdb                    BLAST nucleotide database

No --aligner is needed: an index is built for every aligner whose tool is
installed; an aligner that is not installed is skipped and reported. Pass
--aligner to index for that one aligner only.

Existing files are checked, not just found: an index with a missing file, a
wrong size, or sequence names/lengths that differ from the reference's .fai is
rebuilt; a valid one is kept. Indexes are built under a temporary name and
renamed into place, so an interrupted run never leaves a half-built index
behind. Re-running on a prepared reference only re-checks it.

The reference may be plain or bgzipped. Either way the sequence dictionary is
written under the name GATK derives for itself (genome.fa and genome.fa.gz
both give genome.dict). A genome prepared by an older version, carrying only
genome.fa.gz.dict, is migrated in place.`,
	Example: `  genome-whisperer PrepareFastaFile --reference genome.fa -t 16
  genome-whisperer PrepareFastaFile --reference genome.fa --aligner bwa-mem2`,
	Run: func(cmd *cobra.Command, args []string) {
		refFile, rErr := cmd.Flags().GetString("reference")
		if rErr != nil {
			log.Fatalf("Error getting reference flag: %v", rErr)
		}
		if refFile == "" {
			log.Fatalln("Please provide the reference with --reference")
		}
		threads, tErr := cmd.Flags().GetInt("threads")
		if tErr != nil {
			log.Fatalf("Error getting threads flag: %v", tErr)
		}
		verbose, vErr := cmd.Flags().GetBool("verbose")
		if vErr != nil {
			log.Fatalf("Error getting verbose flag: %v", vErr)
		}

		var err error
		if cmd.Flags().Changed("aligner") {
			aligner, _ := cmd.Flags().GetString("aligner")
			err = utils.PrepareFastaFor(refFile, []string{aligner}, threads, verbose)
		} else {
			err = utils.PrepareFasta(refFile, threads, verbose)
		}
		if err != nil {
			log.Fatalf("Error: %v", err)
		}
	},
}

func init() {
	rootCmd.AddCommand(PrepareFastaFileCmd)
	PrepareFastaFileCmd.Flags().SortFlags = false
	// --reference, --aligner, --threads and --verbose are persistent flags on the root command.
}
