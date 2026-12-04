/*
Copyright © 2025 NAME HERE <EMAIL ADDRESS>
*/
package cmd

import (
	"fmt"
	"os"
	"strings"

	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/gmaffy/genome-whisperer/variants"
	"github.com/spf13/cobra"
)

// HardFilterVCFsCmd represents the HardFilterVCFs command.
var HardFilterVCFsCmd = &cobra.Command{
	Use:   "HardFilterVCFs",
	Short: "Hard filter variants (SNPs and INDELs) using fast parallel streaming",
	Long: `Hard filters a VCF/VCF.GZ using the fast parallel streaming filter (GATK best-practice
or DeepVariant QUAL+GQ profile), writing <input>.hard_filtered.vcf.gz (+ .tbi) and
<input>.lowqual.vcf.gz for rejected records.`,
	Example: `  # GATK best-practice hard filtering
  genome-whisperer HardFilterVCFs -V joint.vcf.gz

  # GATK light filtering (keeps QUAL/QD/MQ/FS/SOR, drops rank-sum tests)
  genome-whisperer HardFilterVCFs -V joint.vcf.gz --light-filtering

  # DeepVariant profile (QUAL + any-sample GQ >= 20)
  genome-whisperer HardFilterVCFs -V joint.vcf.gz --caller deepvariant --min-gq 20`,
	RunE: func(cmd *cobra.Command, args []string) error {
		variant, err := cmd.Flags().GetString("variant")
		if err != nil {
			return err
		}
		if _, err := os.Stat(variant); err != nil {
			return fmt.Errorf("variant file %q is not accessible: %w", variant, err)
		}

		caller, err := cmd.Flags().GetString("caller")
		if err != nil {
			return err
		}
		caller = strings.ToLower(strings.TrimSpace(caller))
		if caller != "gatk" && caller != "deepvariant" {
			return fmt.Errorf("caller must be gatk or deepvariant, got %q", caller)
		}

		verbose, _ := cmd.Flags().GetBool("verbose")
		quick, _ := cmd.Flags().GetBool("quick")
		skipVerification, _ := cmd.Flags().GetBool("skip-verification")

		lightFilter, _ := cmd.Flags().GetBool("light-filtering")
		minGQ, _ := cmd.Flags().GetInt("min-gq")

		minQDSNP, _ := cmd.Flags().GetFloat64("min-qd-snp")
		minQualSNP, _ := cmd.Flags().GetFloat64("min-qual-snp")
		maxSORSNP, _ := cmd.Flags().GetFloat64("max-sor-snp")
		maxFSSNP, _ := cmd.Flags().GetFloat64("max-fs-snp")
		minMQSNP, _ := cmd.Flags().GetFloat64("min-mq-snp")
		minMQRankSNP, _ := cmd.Flags().GetFloat64("min-mqranksum-snp")
		minReadPosRankSNP, _ := cmd.Flags().GetFloat64("min-readposranksum-snp")

		minQDIndel, _ := cmd.Flags().GetFloat64("min-qd-indel")
		minQualIndel, _ := cmd.Flags().GetFloat64("min-qual-indel")
		maxFSIndel, _ := cmd.Flags().GetFloat64("max-fs-indel")
		maxSORIndel, _ := cmd.Flags().GetFloat64("max-sor-indel")
		minReadPosRankIndel, _ := cmd.Flags().GetFloat64("min-readposranksum-indel")

		opts := variants.Options{
			Caller:           caller,
			MinGQ:            minGQ,
			Verbose:          verbose,
			Quick:            quick,
			SkipVerification: skipVerification,
			HardFilter: utils.HardFilterConfig{
				LightFilter:              lightFilter,
				SNP_QD_Min:               minQDSNP,
				SNP_QUAL_Min:             minQualSNP,
				SNP_SOR_Max:              maxSORSNP,
				SNP_FS_Max:               maxFSSNP,
				SNP_MQ_Min:               minMQSNP,
				SNP_MQRankSum_Min:        minMQRankSNP,
				SNP_ReadPosRankSum_Min:   minReadPosRankSNP,
				INDEL_QD_Min:             minQDIndel,
				INDEL_QUAL_Min:           minQualIndel,
				INDEL_FS_Max:             maxFSIndel,
				INDEL_ReadPosRankSum_Min: minReadPosRankIndel,
				INDEL_SOR_Max:            maxSORIndel,
			},
		}

		filteredVCF, err := variants.FilterVcf(opts, variant)
		if err != nil {
			return err
		}
		fmt.Printf("Filtered VCF: %s\n", filteredVCF)
		return nil
	},
}

func init() {
	rootCmd.AddCommand(HardFilterVCFsCmd)
	HardFilterVCFsCmd.Flags().SortFlags = false
	HardFilterVCFsCmd.Flags().StringP("variant", "V", "", "Path to a VCF/variant file")
	_ = HardFilterVCFsCmd.MarkFlagRequired("variant")

	HardFilterVCFsCmd.Flags().Bool("light-filtering", false, "Apply the relaxed (light) filter thresholds")
	HardFilterVCFsCmd.Flags().Int("min-gq", 20, "DeepVariant: minimum genotype quality in at least one sample")

	HardFilterVCFsCmd.Flags().Float64("min-qd-snp", 2.0, "SNPs: minimum QualByDepth")
	HardFilterVCFsCmd.Flags().Float64("min-qual-snp", 30.0, "SNPs: minimum QUAL")
	HardFilterVCFsCmd.Flags().Float64("max-sor-snp", 3.0, "SNPs: maximum StrandOddsRatio")
	HardFilterVCFsCmd.Flags().Float64("max-fs-snp", 60.0, "SNPs: maximum FisherStrand")
	HardFilterVCFsCmd.Flags().Float64("min-mq-snp", 40.0, "SNPs: minimum RMSMappingQuality")
	HardFilterVCFsCmd.Flags().Float64("min-mqranksum-snp", -12.5, "SNPs: minimum MappingQualityRankSumTest")
	HardFilterVCFsCmd.Flags().Float64("min-readposranksum-snp", -8.0, "SNPs: minimum ReadPosRankSumTest")

	HardFilterVCFsCmd.Flags().Float64("min-qd-indel", 2.0, "INDELs: minimum QualByDepth")
	HardFilterVCFsCmd.Flags().Float64("min-qual-indel", 30.0, "INDELs: minimum QUAL")
	HardFilterVCFsCmd.Flags().Float64("max-fs-indel", 200.0, "INDELs: maximum FisherStrand")
	HardFilterVCFsCmd.Flags().Float64("max-sor-indel", 10.0, "INDELs: maximum StrandOddsRatio")
	HardFilterVCFsCmd.Flags().Float64("min-readposranksum-indel", -20.0, "INDELs: minimum ReadPosRankSumTest")
}
