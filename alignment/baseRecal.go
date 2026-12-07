package alignment

import (
	"fmt"
	"log"
	"log/slog"
	"os"
	"path/filepath"
	"runtime"
	"strings"
	"sync"

	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/gmaffy/genome-whisperer/variants"
)

func Recalibrate(ref string, bam string, knownSites []string, logFilePath string, verbose bool) (string, error) {

	logFile, err := os.OpenFile(logFilePath, os.O_RDWR|os.O_CREATE|os.O_APPEND, 0666)
	if err != nil {
		log.Fatalf("Failed to open log file: %v", err)
	}
	defer logFile.Close()

	jsonHandler := slog.NewJSONHandler(logFile, nil)
	jlog := slog.New(jsonHandler)

	logged := utils.ParseLogFile(logFilePath)

	var kslice []string
	for _, site := range knownSites {
		kslice = append(kslice, "--known-sites "+site)
	}
	ks := strings.Join(kslice, " ")
	recalTable := ""
	recalTable2 := ""
	plots := ""
	bqsrBam := ""
	if strings.HasSuffix(bam, ".bam") {
		recalTable = strings.TrimSuffix(bam, ".bam") + "recal_table.txt"
		recalTable2 = strings.TrimSuffix(bam, ".bam") + "recal_table2.txt"
		plots = strings.TrimSuffix(bam, ".bam") + "recal_table_plots.pdf"
		bqsrBam = strings.TrimSuffix(bam, ".bam") + "_bqsr.bam"
	} else {
		recalTable = strings.TrimSuffix(bam, ".cram") + "recal_table.txt"
		recalTable2 = strings.TrimSuffix(bam, ".cram") + "recal_table2.txt"
		plots = strings.TrimSuffix(bam, ".cram") + "recal_table_plots.pdf"
		bqsrBam = strings.TrimSuffix(bam, ".cram") + "_bqsr.cram"

	}

	// ------------------------------------------- GPU (Parabricks) ------------------------------------------------- //
	// One table, applied. The second BaseRecalibrator pass and AnalyzeCovariates
	// only draw the before/after QC plot and are not run on this route, so it
	// records PB_BQSR and a resumed run returns here instead of starting them.
	if utils.StageHasCompleted(logged, "PB_BQSR", bam, "ALL") {
		slog.Info(fmt.Sprintf("BQSR already completed on the GPU for bam file: %s. Skipping ....\n", bam))
		return bqsrBam, nil
	}
	if !utils.StageHasCompleted(logged, "BaseRecalibrator", bam, "ALL") && !utils.StageHasCompleted(logged, "ApplyBQSR", bam, "ALL") {
		pb, gErr := gpuForRef(ref)
		if gErr != nil {
			return "", gErr
		}
		if pb != nil {
			ok, tErr := tryGPU(pb, filepath.Base(bam), "BQSR (bqsr + applybqsr)", func() error {
				if err := PBBqsr(pb, ref, bam, knownSites, recalTable, verbose); err != nil {
					return err
				}
				return PBApplyBqsr(pb, ref, bam, recalTable, bqsrBam, verbose)
			})
			if tErr != nil {
				jlog.Error("BQSR", "PROGRAM", "PB_BQSR", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED- %v", tErr))
				return "", tErr
			}
			if ok {
				logged = markCompleted(logged, jlog, "BQSR", "BaseRecalibrator", bam)
				logged = markCompleted(logged, jlog, "BQSR", "ApplyBQSR", bam)
				markCompleted(logged, jlog, "BQSR", "PB_BQSR", bam)
				return bqsrBam, nil
			}
			// Failed under --gpu auto: clear what it left and run the CPU steps.
			for _, p := range []string{recalTable, bqsrBam, bqsrBam + ".bai", bqsrBam + ".crai"} {
				_ = os.Remove(p)
			}
		}
	}

	// ----------------------------------- First Recalibration table ------------------------------------------------ //
	if utils.StageHasCompleted(logged, "BaseRecalibrator", bam, "ALL") {
		msg := fmt.Sprintf("BaseRecalibrator already completed for bam file: %s. Skipping ....\n", bam)
		slog.Info(msg)

	} else {
		jlog.Info("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		cmdStr := fmt.Sprintf(`gatk BaseRecalibrator -R %s -I %s %s -O %s --maximum-cycle-value %d --tmp-dir %s`, ref, bam, ks, recalTable, MaxCycleValue, WorkTmpDir(recalTable))
		slog.Info(fmt.Sprintf("%s\n-------------------------------------------------\n\n", cmdStr))

		if verbose {
			err = utils.RunBashCmdVerbose(cmdStr)
		} else {
			err = utils.RunBashCmd(cmdStr)
		}
		if err != nil {
			jlog.Error("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED- %v", err))
			slog.Error("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED- %v", err))
			return "", err
		}
		jlog.Info("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bam, "STATUS", "COMPLETED")
	}

	// ------------------------------------------------ Apply BQSR -------------------------------------------------- //
	if utils.StageHasCompleted(logged, "ApplyBQSR", bam, "ALL") {
		msg := fmt.Sprintf("ApplyBQSR already completed for bam file: %s. Skipping ....\n", bam)
		slog.Info(msg)

	} else {
		jlog.Info("BQSR", "PROGRAM", "ApplyBQSR", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		aCmdStr := fmt.Sprintf(`gatk ApplyBQSR -R %s -I %s -bqsr %s -O %s --tmp-dir %s`, ref, bam, recalTable, bqsrBam, WorkTmpDir(bqsrBam))
		slog.Info(fmt.Sprintf("%s\n-------------------------------------------------\n\n", aCmdStr))
		var aErr error
		if verbose {
			aErr = utils.RunBashCmdVerbose(aCmdStr)
		} else {
			aErr = utils.RunBashCmd(aCmdStr)
		}
		if aErr != nil {
			jlog.Error("BQSR", "PROGRAM", "ApplyBQSR", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED- %v", aErr))
			slog.Error("BQSR", "PROGRAM", "ApplyBQSR", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED- %v", aErr))
			return "", aErr
		}
		jlog.Info("BQSR", "PROGRAM", "ApplyBQSR", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "ApplyBQSR", "SAMPLE", bam, "STATUS", "COMPLETED")
	}

	// -------------------------------------- 2nd Recalibration table ----------------------------------------------- //
	if utils.StageHasCompleted(logged, "BaseRecalibrator", bqsrBam, "ALL") {
		msg := fmt.Sprintf("BaseRecalibrator already completed for bam file: %s. Skipping ....\n", bam)
		slog.Info(msg)

	} else {
		jlog.Info("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bqsrBam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		cmdStr2 := fmt.Sprintf(`gatk BaseRecalibrator -R %s -I %s %s -O %s --maximum-cycle-value %d --tmp-dir %s`, ref, bqsrBam, ks, recalTable2, MaxCycleValue, WorkTmpDir(recalTable2))
		slog.Info(fmt.Sprintf("%s\n-------------------------------------------------\n\n", cmdStr2))

		var bErr error
		if verbose {
			bErr = utils.RunBashCmdVerbose(cmdStr2)
		} else {
			bErr = utils.RunBashCmd(cmdStr2)
		}
		if bErr != nil {
			jlog.Error("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bqsrBam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED- %v", err))
			slog.Error("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bqsrBam, "STATUS", fmt.Sprintf("FAILED- %v", err))
			return "", bErr
		}
		jlog.Info("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bqsrBam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "BaseRecalibrator", "SAMPLE", bqsrBam, "STATUS", "COMPLETED")
	}

	// ------------------------------------------ Analyse Covariates ------------------------------------------------ //
	if utils.StageHasCompleted(logged, "AnalyzeCovariates", bqsrBam, "ALL") {
		msg := fmt.Sprintf("AnalyzeCovariates already completed for bam file: %s. Skipping ....\n", bam)
		slog.Info(msg)

	} else {
		jlog.Info("BQSR", "PROGRAM", "AnalyzeCovariates", "SAMPLE", bqsrBam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		cmdStrA := fmt.Sprintf(`gatk AnalyzeCovariates -before %s -after %s -plots %s --tmp-dir %s`, recalTable, recalTable2, plots, WorkTmpDir(plots))
		slog.Info(fmt.Sprintf("%s\n-------------------------------------------------\n\n", cmdStrA))

		var A2err error
		if verbose {
			A2err = utils.RunBashCmdVerbose(cmdStrA)
		} else {
			A2err = utils.RunBashCmd(cmdStrA)
		}
		if A2err != nil {
			jlog.Error("BQSR", "PROGRAM", "AnalyzeCovariates", "SAMPLE", bqsrBam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED- %v", err))
			slog.Error("BQSR", "PROGRAM", "AnalyzeCovariates", "SAMPLE", bqsrBam, "STATUS", fmt.Sprintf("FAILED- %v", err))
			return "", A2err
		}
		jlog.Info("BQSR", "PROGRAM", "AnalyzeCovariates", "SAMPLE", bqsrBam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "AnalyzeCovariates", "SAMPLE", bqsrBam, "STATUS", "COMPLETED")

	}

	return bqsrBam, nil

}

func DbSnpBqsr(ref string, bams []string, knownSites []string, threadsPerSample int, logFilePath string) error {
	fmt.Println("dbSnpBqsr")
	// ------------------------------------------- Open log file ---------------------------------------------------- //
	logFile, err := os.OpenFile(logFilePath, os.O_RDWR|os.O_CREATE|os.O_APPEND, 0666)
	if err != nil {
		log.Fatalf("Failed to open log file: %v", err)
	}
	defer logFile.Close()

	jsonHandler := slog.NewJSONHandler(logFile, nil)
	jlog := slog.New(jsonHandler)

	logged := utils.ParseLogFile(logFilePath)

	totalCores := runtime.NumCPU()
	fmt.Printf("Available CPU cores: %d\n", totalCores)

	numJobs := totalCores / threadsPerSample
	if numJobs < 1 {
		numJobs = 1
		threadsPerSample = totalCores
	}

	var wg sync.WaitGroup
	sem := make(chan struct{}, numJobs)

	for _, bam := range bams {
		wg.Add(1)
		sem <- struct{}{}
		go func(bam string) {
			defer wg.Done()
			defer func() { <-sem }()
			jlog.Info("BQSR", "PROGRAM", "RECALIBRATE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
			slog.Info("BQSR", "PROGRAM", "RECALIBRATE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
			if utils.StageHasCompleted(logged, "RECALIBRATE", bam, "ALL") {
				msg := fmt.Sprintf("RECALIBRATE already completed for bam file: %s. Skipping ....\n", bam)
				slog.Info(msg)
			} else {
				bqsrBam, err := Recalibrate(ref, bam, knownSites, logFilePath, true)
				if err != nil {
					jlog.Error("BQSR", "PROGRAM", "RECALIBRATE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
					slog.Error("BQSR", "PROGRAM", "RECALIBRATE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
					return
				}
				jlog.Info("BQSR", "PROGRAM", "RECALIBRATE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("COMPLETED - BQSR BAM: %s", bqsrBam))

			}

			jlog.Info("BQSR", "PROGRAM", "RECALIBRATE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
			slog.Info("BQSR", "PROGRAM", "RECALIBRATE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")

		}(bam)
	}

	wg.Wait()
	return nil
}

func CreateKnownVariants(ref string, bam string, logFilePath string, gatkLogLevel string, verbose bool) ([]string, error) {

	// ------------------------------------------- Open log file ---------------------------------------------------- //
	logFile, err := os.OpenFile(logFilePath, os.O_RDWR|os.O_CREATE|os.O_APPEND, 0666)
	if err != nil {
		log.Fatalf("Failed to open log file: %v", err)
	}
	defer logFile.Close()

	jsonHandler := slog.NewJSONHandler(logFile, nil)
	jlog := slog.New(jsonHandler)

	jlog.Info("BQSR", "PROGRAM", "INITIALISE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
	slog.Info("BQSR", "PROGRAM", "INITIALISE", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")

	logged := utils.ParseLogFile(logFilePath)

	// --------------------------------------------- Output Paths --------------------------------------------------- //
	baseName := ""
	if strings.HasSuffix(bam, ".bam") {
		baseName = strings.TrimSuffix(bam, ".bam")
	} else {
		baseName = strings.TrimSuffix(bam, ".cram")
	}
	rawVCF := baseName + ".raw.vcf.gz"
	snpVCF := baseName + ".raw.SNP.vcf.gz"
	indelVCF := baseName + ".raw.INDEL.vcf.gz"
	hardFilteredSnpVCF := baseName + ".raw.SNP.hard_filtered.vcf.gz"
	hardFilteredIndelVCF := baseName + ".raw.INDEL.hard_filtered.vcf.gz"

	// --------------------------------------------- Haplotype Caller ----------------------------------------------- //
	if utils.StageHasCompleted(logged, "HaplotypeCaller", bam, "ALL") {
		msg := fmt.Sprintf("HaplotypeCaller already completed for bam file: %s. Skipping ...\n\n---------------------------\n\n", bam)
		slog.Info(msg)

	} else if done, gErr := bootstrapHaplotypeCallerOnGPU(ref, bam, rawVCF, verbose); gErr != nil {
		jlog.Error("BQSR", "PROGRAM", "HaplotypeCaller", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", gErr))
		return []string{}, gErr
	} else if done {
		logged = markCompleted(logged, jlog, "BQSR", "HaplotypeCaller", bam)
	} else {
		cmdStrHap := fmt.Sprintf(`gatk HaplotypeCaller -R %s -I %s -O %s --tmp-dir %s`, ref, bam, rawVCF, WorkTmpDir(rawVCF))
		fmt.Println(cmdStrHap)
		jlog.Info("BQSR", "PROGRAM", "HaplotypeCaller", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		slog.Info(fmt.Sprintf("%s\n-------------------------------------------------\n\n", cmdStrHap))

		err = utils.RunBashCmdVerbose(cmdStrHap)
		if err != nil {
			jlog.Error("BQSR", "PROGRAM", "HaplotypeCaller", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
			slog.Error("BQSR", "PROGRAM", "HaplotypeCaller", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED - %v", err))
			return []string{}, err
		}
		jlog.Info("BQSR", "PROGRAM", "HaplotypeCaller", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "HaplotypeCaller", "SAMPLE", bam, "STATUS", "COMPLETED")
	}

	// --------------------------------------------- Select SNPs ---------------------------------------------------- //
	fmt.Println("Get SNPs and INDELs vcf files from raw VCF file ...")
	if utils.StageHasCompleted(logged, "SelectSNPs", bam, "ALL") {
		msg := fmt.Sprintf("SelectSNPs already completed for bam file: %s. Skipping\n", bam)
		slog.Info(msg)

	} else {
		jlog.Info("BQSR", "PROGRAM", "SelectSNPs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		slog.Info("BQSR", "PROGRAM", "SelectSNPs", "SAMPLE", bam, "STATUS", "STARTED")
		aSnpVCF, err := variants.GetVariantType(rawVCF, "SNP", gatkLogLevel, verbose)
		if err != nil {
			jlog.Error("BQSR", "PROGRAM", "SelectSNPs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
			slog.Error("BQSR", "PROGRAM", "SelectSNPs", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED - %v", err))
			return []string{}, err
		}
		jlog.Info("BQSR", "PROGRAM", "SelectSNPs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "SelectSNPs", "SAMPLE", bam, "STATUS", "COMPLETED")
		snpVCF = aSnpVCF
	}

	// --------------------------------------------- Select INDELs -------------------------------------------------- //
	if utils.StageHasCompleted(logged, "SelectINDELs", bam, "ALL") {
		msg := fmt.Sprintf("SelectINDELs already completed for bam file: %s. Skipping ..\n\n-------------------------------------------\n\n", bam)
		slog.Info(msg)

	} else {
		jlog.Info("BQSR", "PROGRAM", "SelectINDELs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		slog.Info("BQSR", "PROGRAM", "SelectINDELs", "SAMPLE", bam, "STATUS", "STARTED")

		aIndelVCF, err := variants.GetVariantType(rawVCF, "INDEL", gatkLogLevel, verbose)
		if err != nil {
			jlog.Error("BQSR", "PROGRAM", "SelectINDELs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
			slog.Error("BQSR", "PROGRAM", "SelectINDELs", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED - %v", err))
			return []string{}, err
		}
		jlog.Info("BQSR", "PROGRAM", "SelectINDELs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "SelectINDELs", "SAMPLE", bam, "STATUS", "COMPLETED")
		indelVCF = aIndelVCF

	}

	// ---------------------------------------- HARD FILTER SNPs ---------------------------------------------------- //
	if utils.StageHasCompleted(logged, "HardFilterSNPs", bam, "ALL") {
		msg := fmt.Sprintf("HardFilterSNPs already completed for bam file: %s. Skipping\n", bam)
		slog.Info(msg)
	} else {
		jlog.Info("BQSR", "PROGRAM", "HardFilterSNPs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		slog.Info("BQSR", "PROGRAM", "HardFilterSNPs", "SAMPLE", bam, "STATUS", "STARTED")

		hfSnpVCF, err := variants.FilterVcf(variants.Options{
			Caller:     "gatk",
			HardFilter: variants.DefaultHardFilterConfig(),
			Verbose:    verbose,
		}, snpVCF)
		if err != nil {
			jlog.Error("BQSR", "PROGRAM", "HardFilterSNPs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
			slog.Error("BQSR", "PROGRAM", "HardFilterSNPs", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED - %v", err))
			return []string{}, err
		}
		jlog.Info("BQSR", "PROGRAM", "HardFilterSNPs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "HardFilterSNPs", "SAMPLE", bam, "STATUS", "COMPLETED")
		hardFilteredSnpVCF = hfSnpVCF
	}

	// -------------------------------------- HARD FILTER INDELS ---------------------------------------------------- //
	if utils.StageHasCompleted(logged, "HardFilterINDELs", bam, "ALL") {
		msg := fmt.Sprintf("HardFilterINDELs already completed for bam file: %s. Skipping\n", bam)
		slog.Info(msg)
	} else {
		jlog.Info("BQSR", "PROGRAM", "HardFilterINDELs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
		slog.Info("BQSR", "PROGRAM", "HardFilterINDELs", "SAMPLE", bam, "STATUS", "STARTED")
		hfIndelVCF, err := variants.FilterVcf(variants.Options{
			Caller:     "gatk",
			HardFilter: variants.DefaultHardFilterConfig(),
			Verbose:    verbose,
		}, indelVCF)
		if err != nil {
			jlog.Error("BQSR", "PROGRAM", "HardFilterINDELs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
			slog.Error("BQSR", "PROGRAM", "HardFilterINDELs", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED - %v", err))
			return []string{}, err
		}
		jlog.Info("BQSR", "PROGRAM", "HardFilterINDELs", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "HardFilterINDELs", "SAMPLE", bam, "STATUS", "COMPLETED")
		hardFilteredIndelVCF = hfIndelVCF
	}

	_, sErr := os.Stat(hardFilteredSnpVCF)
	_, iErr := os.Stat(hardFilteredIndelVCF)
	if sErr != nil || iErr != nil {
		msg := fmt.Sprintf("Hard Filtered VCF files not found for bam file: %s. Skipping\n", bam)
		slog.Info(msg)
		return []string{}, fmt.Errorf("%s", msg)
	}

	knownSites := []string{hardFilteredSnpVCF, hardFilteredIndelVCF}
	return knownSites, nil

}

func BootstrapBqsr(ref string, bams []string, threadsPerSample int, logFilePath string, gatkLogLevel string, verbose bool) error {
	fmt.Println("bootstrapBqsr")
	logFile, err := os.OpenFile(logFilePath, os.O_RDWR|os.O_CREATE|os.O_APPEND, 0666)
	if err != nil {
		log.Fatalf("Failed to open log file: %v", err)
	}
	defer logFile.Close()

	jsonHandler := slog.NewJSONHandler(logFile, nil)

	jlog := slog.New(jsonHandler)

	logged := utils.ParseLogFile(logFilePath)

	jlog.Info("BQSR", "PROGRAM", "INITIALISE", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", "STARTED") //, "CMD", "ALL")
	slog.Info("BQSR", "PROGRAM", "INITIALISE", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", "STARTED") //, "CMD", "ALL")

	totalCores := runtime.NumCPU()
	fmt.Printf("Available CPU cores: %d\n", totalCores)

	numJobs := totalCores / threadsPerSample
	if numJobs < 1 {
		numJobs = 1
		threadsPerSample = totalCores
	}

	var wg sync.WaitGroup
	sem := make(chan struct{}, numJobs)

	var knownSites []string
	var mu sync.Mutex
	// -------------------------------- Get Known variants from each bam file --------------------------------------- //
	for _, bam := range bams {
		wg.Add(1)
		sem <- struct{}{}
		go func(bam string) {
			defer wg.Done()
			defer func() { <-sem }()

			var newSites []string
			if utils.StageHasCompleted(logged, "CREATE_KNOWN_VARIANTS", bam, "ALL") {
				msg := fmt.Sprintf("CREATE_KNOWN_VARIANTS already completed for bam file: %s. Skipping\n", bam)
				slog.Info(msg)

				baseName := ""
				if strings.HasSuffix(bam, ".bam") {
					baseName = strings.TrimSuffix(bam, ".bam")
				} else {
					baseName = strings.TrimSuffix(bam, ".cram")
				}
				hardFilteredSnpVCF := baseName + ".raw.SNP.hard_filtered.vcf.gz"
				hardFilteredIndelVCF := baseName + ".raw.INDEL.hard_filtered.vcf.gz"
				newSites = []string{hardFilteredSnpVCF, hardFilteredIndelVCF}
			} else {
				fmt.Printf("Creating known variants for bam file: %s\n", bam)
				jlog.Info("BQSR", "PROGRAM", "CREATE_KNOWN_VARIANTS", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "STARTED")
				slog.Info("BQSR", "PROGRAM", "CREATE_KNOWN_VARIANTS", "SAMPLE", bam, "STATUS", "STARTED")

				sites, err := CreateKnownVariants(ref, bam, logFilePath, gatkLogLevel, verbose)
				if err != nil {
					jlog.Error("BQSR", "PROGRAM", "CREATE_KNOWN_VARIANTS", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
					slog.Error("BQSR", "PROGRAM", "CREATE_KNOWN_VARIANTS", "SAMPLE", bam, "STATUS", fmt.Sprintf("FAILED - %v", err))
					return
				}
				newSites = sites

				jlog.Info("BQSR", "PROGRAM", "CREATE_KNOWN_VARIANTS", "SAMPLE", bam, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
				slog.Info("BQSR", "PROGRAM", "CREATE_KNOWN_VARIANTS", "SAMPLE", bam, "STATUS", "COMPLETED")
			}

			if len(newSites) > 0 {
				mu.Lock()
				knownSites = append(knownSites, newSites...)
				mu.Unlock()
			}

		}(bam)
	}
	wg.Wait()

	// --------------------------------------------- Run BQSR ------------------------------------------------------- //
	jlog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", "STARTED")
	slog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "STATUS", "STARTED")
	err = DbSnpBqsr(ref, bams, knownSites, threadsPerSample, logFilePath)
	if err != nil {
		jlog.Error("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
		slog.Error("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
		return err
	}
	jlog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
	slog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "STATUS", "COMPLETED")

	return nil
}

func BQSRconfig(configPath string, bootstrap bool, threadsPerSample int, logFilePath string, gatkLogLevel string, verbose bool) {

	// ----------------------------------------- Log file ----------------------------------------------------------- //
	logFile, err := os.OpenFile(logFilePath, os.O_RDWR|os.O_CREATE|os.O_APPEND, 0666)
	if err != nil {
		log.Fatalf("Failed to open log file: %v", err)
	}
	defer logFile.Close()

	jsonHandler := slog.NewJSONHandler(logFile, nil)

	jlog := slog.New(jsonHandler)

	// ----------------------------------------- Read Config File --------------------------------------------------- //
	fmt.Println("Reading config file ...")
	cfg, err := utils.ReadConfig(configPath)
	if err != nil {
		fmt.Printf("Error reading config: %v\n", err)
		return
	}

	// ------------------------------------------ Checking  Bam Paths ----------------------------------------------- //

	refFile := cfg.Reference
	bams := cfg.Bams
	knownSites := cfg.KnownSites

	fmt.Printf("bams: %v\n", bams)
	if len(bams) == 0 {
		fmt.Println("You must provide at least one bam file")
		return
	} else {
		for i, _ := range bams {
			_, err := os.Stat(bams[i])
			if err != nil {
				fmt.Printf("Bam file: %s is not a valid file path", bams[i])
				log.Fatal(err)
			}
		}
	}

	// ------------------------------------------- Create log file -------------------------------------------------- //
	// ----------------------------------- Create/Open log file ----------------------------------------------------- //
	fmt.Println("Reading log file ...")

	if len(knownSites) == 0 && bootstrap == false {
		fmt.Println("Either pass a known-sites file or enable bootstrap method")
		return
	} else if len(knownSites) == 0 && bootstrap == true {
		fmt.Println("Running with bootstrap method")
		err := BootstrapBqsr(refFile, bams, threadsPerSample, logFilePath, gatkLogLevel, verbose)
		if err != nil {
			return
		}
	} else if len(knownSites) > 0 {
		fmt.Println("Running with known-sites flag")
		// -------------------------------- Checking Known sites file paths ----------------------------------------- //
		for j, _ := range knownSites {
			_, err := os.Stat(knownSites[j])
			if err != nil {
				fmt.Printf("Known-sites file: %s is not a valid file path", knownSites[j])
				log.Fatal(err)
			}
		}

		// ----------------------------------- Running dbSnpBQSR ---------------------------------------------------- //
		jlog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", "STARTED")
		slog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "STATUS", "STARTED")
		err := DbSnpBqsr(refFile, bams, knownSites, threadsPerSample, logFilePath)
		if err != nil {
			jlog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
			slog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "STATUS", fmt.Sprintf("FAILED - %v", err))
			return
		}
		jlog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
		slog.Info("BQSR", "PROGRAM", "BQSR", "SAMPLE", "ALL", "STATUS", "COMPLETED")

	} else {
		fmt.Println("Choose either pass a known-sites file or enable bootstrap method, but not both")
		return
	}
}
