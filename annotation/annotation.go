package annotation

import (
	"bufio"
	"bytes"
	"fmt"
	"io"
	"regexp"
	"time"

	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/schollz/progressbar/v3"

	"os"
	"os/exec"
	"path/filepath"
	"strings"
)

const (
	initialTSVBufBytes = 1024 * 1024
	maxTSVLineBytes    = 100 * 1024 * 1024
)

type prgEntry struct {
	percIdent    string
	qlenMatchLen string
	eval         string
}

func checkSnpEffDB(db string) error {
	getDbCmdStr := fmt.Sprintf(`snpEff databases | grep "%s" | awk '{print $1}'`, db)
	getDbCmd := exec.Command("bash", "-c", getDbCmdStr)

	var stdoutBuf bytes.Buffer
	getDbCmd.Stdout = &stdoutBuf
	getDbCmd.Stderr = os.Stderr

	getDbErr := getDbCmd.Run()
	if getDbErr != nil {
		fmt.Printf("could not get database: %s\n", getDbErr)
		if exitError, ok := getDbErr.(*exec.ExitError); ok {

			if exitError.ExitCode() == 1 {
				fmt.Printf("No database matching '%s' found by grep.\n", db)
				return getDbErr
			}
		}
		return getDbErr

	}
	output := stdoutBuf.String()
	cleanedOutput := strings.TrimSpace(output)

	if cleanedOutput == "" {
		fmt.Printf("No database matching '%s' found in snpEff databases output.\n", db)
		return fmt.Errorf("No database matching '%s' found in snpEff databases output.\n", db)
	}

	matches := strings.Split(cleanedOutput, "\n")

	for _, match := range matches {
		trimmedMatch := strings.TrimSpace(match)
		if trimmedMatch == db {
			fmt.Printf("Database '%s' found in snpEff databases output.\n", db)
			return nil
		}

	}
	fmt.Printf("Here are some matches from installed databases:\n\n")
	for _, match := range matches {
		fmt.Printf("%s\n", match)
	}
	fmt.Printf("\n")
	return fmt.Errorf("Database '%s' not found in snpEff databases output.\n", db)

}

func RunSnpEff(vcfs []string, db string, bsaseq bool) (error, []string, []string) {
	// --------------------------------------------------- Get Config file ---------------------------------------- //
	snEffPath, err := exec.LookPath("snpEff")
	if err != nil {
		return fmt.Errorf("snpEff not found: %w", err), []string{}, []string{}
	}

	scriptsDir := filepath.Dir(snEffPath)
	snpEffDir := filepath.Dir(scriptsDir)
	configPath := filepath.Join(snpEffDir, "snpEff.config")

	_, rErr := os.Stat(configPath)
	if rErr != nil {
		fmt.Printf("Tried to find snpEff config file at: %s. It does not exist\n\n", configPath)
		return rErr, []string{}, []string{}
	}
	//fmt.Printf("snpEff config file found at %s\n", configPath)

	// --------------------------------------------- Check if database exists --------------------------------------- //
	fmt.Printf("Checking if database %s is installed ...\n\n", db)
	dbErr := checkSnpEffDB(db)
	if dbErr != nil {
		fmt.Printf("No exact match for %s found in snpEff databases\n\n", db)
		dbDir := filepath.Join(snpEffDir, "data")
		dbs, dataErr := os.ReadDir(dbDir)
		if dataErr != nil {
			fmt.Printf("You have not installed any custom databases\n\n")
			fmt.Printf("Please install a custom database or look for installed databases by running: snpEff databases\n\n")
		} else {
			fmt.Printf("Here are the databases you have installed yourself \n\n")
			for _, dir := range dbs {

				if dir.IsDir() {
					fmt.Printf("%s\n", dir.Name())
				}
			}
			fmt.Printf("\n")
			fmt.Printf("Please install a custom database or look for installed databases by running: snpEff databases\n\n")
		}
		return dbErr, []string{}, []string{}
	}
	fmt.Printf("DATABASE FOUND: %s\n", db)

	// ------------------------------------------------ Run SnpEff -------------------------------------------------- //
	var tsvFiles []string
	var vcfFiles []string
	for _, vcf := range vcfs {
		var snpEffVcf string
		var snpEffTsv string

		if strings.HasSuffix(vcf, ".vcf.gz") {
			snpEffVcf = strings.TrimSuffix(vcf, ".vcf.gz") + ".snpEff.vcf"
			snpEffTsv = strings.TrimSuffix(vcf, ".vcf.gz") + ".snpEff.tsv"
		} else if strings.HasSuffix(vcf, ".vcf") {
			snpEffVcf = strings.TrimSuffix(vcf, ".vcf") + ".snpEff.vcf"
			snpEffTsv = strings.TrimSuffix(vcf, ".vcf") + ".snpEff.tsv"
		} else {
			fmt.Println("vcf file must be in vcf or vcf.gz format")
			return fmt.Errorf("vcf file must be in vcf or vcf.gz format"), []string{}, []string{}
		}

		snpEffCmdStr := fmt.Sprintf(`snpEff -c %s -v -o gatk %s %s > %s`, configPath, db, vcf, snpEffVcf)
		fmt.Println(snpEffCmdStr)
		err := utils.RunBashCmdVerbose(snpEffCmdStr)
		if err != nil {
			return err, []string{}, []string{}
		}

		fmt.Println("Converting vcf to table")
		var vtCmdStr string
		if bsaseq {
			vtCmdStr = fmt.Sprintf(`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -GF AD -GF DP -GF GQ -F EFF -O %s`, snpEffVcf, snpEffTsv)
		} else {
			vtCmdStr = fmt.Sprintf(`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -F EFF -O %s`, snpEffVcf, snpEffTsv)
		}
		fmt.Println(vtCmdStr)
		terr := utils.RunBashCmdVerbose(vtCmdStr)
		if terr != nil {
			return terr, []string{}, []string{}
		}

		sErr, splitSnpEffTsv := splitEffColumns(snpEffTsv)
		if sErr != nil {
			return sErr, []string{}, []string{}
		}
		tsvFiles = append(tsvFiles, splitSnpEffTsv)
		vcfFiles = append(vcfFiles, snpEffVcf)

	}

	return nil, tsvFiles, vcfFiles
}

type SnpEffEffect struct {
	Effect            string
	Impact            string
	FunctionalClass   string
	CodonChange       string
	AminoAcidChange   string
	GeneName          string
	TranscriptBiotype string
	GeneCoding        string
	TranscriptID      string
	Errors            string
	Warnings          string
}

func parseEffColumn(effColValue string) SnpEffEffect {
	eff := SnpEffEffect{}

	matchEffect := regexp.MustCompile(`^([^(]+)`).FindStringSubmatch(effColValue)
	if len(matchEffect) > 1 {
		eff.Effect = strings.TrimSpace(matchEffect[1])
	}

	var innerContent string
	matchInside := regexp.MustCompile(`\(([^)]*)\)`).FindStringSubmatch(effColValue)
	if len(matchInside) > 1 {
		innerContent = matchInside[1]
	}

	parts := strings.Split(innerContent, "|")

	fieldPointers := []*string{
		&eff.Impact, &eff.FunctionalClass, &eff.CodonChange,
		&eff.AminoAcidChange, &eff.GeneName, &eff.TranscriptBiotype,
		&eff.GeneCoding, &eff.TranscriptID, &eff.Errors, &eff.Warnings,
	}

	for i, part := range parts {
		if i < len(fieldPointers) {
			*fieldPointers[i] = strings.TrimSpace(part)
		}
	}

	return eff
}

func splitEffColumns(effFile string) (error, string) {
	fmt.Printf("Splitting EFF column in file: %s \n\n ", effFile)
	inputFile, err := os.Open(effFile)
	if err != nil {
		return fmt.Errorf("failed to open input file %s: %w", effFile, err), ""
	}
	defer inputFile.Close()
	scanner := bufio.NewScanner(inputFile)
	buf := make([]byte, 0, initialTSVBufBytes)
	scanner.Buffer(buf, maxTSVLineBytes)

	if !scanner.Scan() {
		if err := scanner.Err(); err != nil {
			return fmt.Errorf("error reading input file %s: %w", effFile, err), ""
		}
		return fmt.Errorf("input file %s is empty or has no header", effFile), ""
	}
	headerLine := scanner.Text()
	originalHeaders := strings.Split(headerLine, "\t")

	effColIndex := -1
	var otherHeaders []string
	for i, h := range originalHeaders {
		if h == "EFF" {
			effColIndex = i
		} else {
			otherHeaders = append(otherHeaders, h)
		}
	}

	if effColIndex == -1 {
		return fmt.Errorf("EFF column not found in header: %s", headerLine), ""
	}

	snpEffNewHeaders := []string{
		"SNPEFF_EFFECT", "SNPEff_IMPACT", "SNPEFF_FUNCTIONAL_CLASS",
		"SNPEFF_CODON_CHANGE", "SNPEFF_AMINO_ACID_CHANGE", "SNPEFF_GENE_NAME",
		"SNPEFF_TRANSCRIPT_BIOTYPE", "SNPEFF_GENE_CODING",
		"SNPEFF_TRANSCRIPT_ID", "ERRORS", "WARNINGS",
	}

	newHeader := strings.Join(otherHeaders, "\t") + "\t" + strings.Join(snpEffNewHeaders, "\t")

	outputFileName := strings.Replace(effFile, ".tsv", "_EFF.tsv", 1)
	if !strings.HasSuffix(effFile, ".tsv") {
		outputFileName = effFile + "_EFF.tsv"
	}

	fmt.Printf("Writing to file: %s ...\n", outputFileName)
	outputFile, err := os.Create(outputFileName)
	if err != nil {
		return fmt.Errorf("failed to create output file %s: %w", outputFileName, err), ""
	}
	closed := false
	defer func() {
		if !closed {
			outputFile.Close()
		}
	}()

	writer := bufio.NewWriter(outputFile)
	_, err = writer.WriteString(newHeader + "\n")
	if err != nil {
		return fmt.Errorf("failed to write header to output file: %w", err), ""
	}

	lineNum := 1
	for scanner.Scan() {
		lineNum++
		line := scanner.Text()
		fields := strings.Split(line, "\t")

		if len(fields) != len(originalHeaders) {
			fmt.Fprintf(os.Stderr, "Warning: Skipping line %d due to inconsistent column count. Expected %d, got %d. Line: %s\n",
				lineNum, len(originalHeaders), len(fields), line)
			continue
		}

		effColValue := fields[effColIndex]
		snpEffData := parseEffColumn(effColValue)

		var outputFields []string
		for i, fieldVal := range fields {
			if i != effColIndex { // Add all original fields except the "EFF" column
				outputFields = append(outputFields, fieldVal)
			}
		}

		outputFields = append(outputFields,
			snpEffData.Effect,
			snpEffData.Impact,
			snpEffData.FunctionalClass,
			snpEffData.CodonChange,
			snpEffData.AminoAcidChange,
			snpEffData.GeneName,
			snpEffData.TranscriptBiotype,
			snpEffData.GeneCoding,
			snpEffData.TranscriptID,
			snpEffData.Errors,
			snpEffData.Warnings,
		)

		_, err = writer.WriteString(strings.Join(outputFields, "\t") + "\n")
		if err != nil {
			return fmt.Errorf("failed to write line %d to output file: %w", lineNum, err), ""
		}
	}

	if err := scanner.Err(); err != nil {
		return fmt.Errorf("error reading input file: %w", err), ""
	}

	if err := writer.Flush(); err != nil {
		return fmt.Errorf("failed to flush output file %s: %w", outputFileName, err), ""
	}
	closed = true
	if err := outputFile.Close(); err != nil {
		return fmt.Errorf("failed to close output file %s: %w", outputFileName, err), ""
	}
	return nil, outputFileName
}

func AddDescriptions(variants []string, desc string, bsaseq bool) (error, []string) {
	fmt.Println("Variants: ", variants)
	fmt.Println("Gene Description File: ", desc)

	// ========================================== Read description file ============================================= //
	fmt.Printf("Reading description file: %s ...............................\n", desc)

	geneDesc, err := readGeneDescriptions(desc)
	if err != nil {
		return err, nil
	}

	fmt.Printf("Loaded %d gene descriptions\n-------------------------------------------------\n\n", len(geneDesc))

	// ============================================ Process variant files =========================================== //

	var descTsvFiles []string

	for _, variantFile := range variants {
		outputFileName, err := addDescriptionsToFile(variantFile, desc, geneDesc, bsaseq)
		if err != nil {
			return err, nil
		}
		descTsvFiles = append(descTsvFiles, outputFileName)
		fmt.Printf("Created: %v\n\n", outputFileName)
	}

	return nil, descTsvFiles
}

func addDescriptionsToFile(variantFile, desc string, geneDesc map[string]string, bsaseq bool) (string, error) {
	var snpEffTsv io.Reader
	var outputFileName string

	// -------------------------------------------- Input detection --------------------------------------------- //

	if strings.HasSuffix(variantFile, ".tsv") || strings.HasSuffix(variantFile, ".txt") {
		fmt.Printf("Processing tsv file: %s\n\n", variantFile)

		f, err := os.Open(variantFile)
		if err != nil {
			return "", fmt.Errorf("failed to open %s: %w", variantFile, err)
		}
		defer f.Close()

		snpEffTsv = f
		outputFileName = strings.TrimSuffix(strings.TrimSuffix(variantFile, ".tsv"), ".txt") + "_DESC.tsv"

	} else if strings.HasSuffix(variantFile, ".vcf") || strings.HasSuffix(variantFile, ".vcf.gz") {
		fmt.Printf("Processing vcf file: %s\n\n", variantFile)
		fmt.Println("Converting VCF to table")

		var variantTsvFile string

		if strings.HasSuffix(variantFile, ".vcf") {
			variantTsvFile = strings.TrimSuffix(variantFile, ".vcf") + ".tsv"
		} else {
			variantTsvFile = strings.TrimSuffix(variantFile, ".vcf.gz") + ".tsv"
		}

		var vtCmdStr string

		if bsaseq {
			vtCmdStr = fmt.Sprintf(
				`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -GF AD -GF DP -GF GQ -F EFF -O %s`,
				variantFile, variantTsvFile)
		} else {
			vtCmdStr = fmt.Sprintf(
				`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -F EFF -O %s`,
				variantFile, variantTsvFile)
		}

		if err := utils.RunBashCmdVerbose(vtCmdStr); err != nil {
			return "", err
		}

		sErr, splitFile := splitEffColumns(variantTsvFile)
		if sErr != nil {
			return "", sErr
		}

		f, err := os.Open(splitFile)
		if err != nil {
			return "", fmt.Errorf("failed to open %s: %w", splitFile, err)
		}
		defer f.Close()

		snpEffTsv = f
		outputFileName = strings.TrimSuffix(splitFile, ".tsv") + "_DESC.tsv"

	} else {
		return "", fmt.Errorf("invalid variant file format: %s", variantFile)
	}

	innerScanner := bufio.NewScanner(snpEffTsv)
	innerScanner.Buffer(make([]byte, 0, initialTSVBufBytes), maxTSVLineBytes)

	// ----------------------------------------- Check variant file header ------------------------------------- //

	if !innerScanner.Scan() {
		if err := innerScanner.Err(); err != nil {
			return "", fmt.Errorf("reading %s: %w", variantFile, err)
		}
		return "", fmt.Errorf("file %s empty", variantFile)
	}

	headerLine := innerScanner.Text()
	headers := strings.Split(headerLine, "\t")

	geneIdx := -1
	transIdx := -1

	for i, h := range headers {
		if h == "SNPEFF_GENE_NAME" {
			geneIdx = i
		}
		if h == "SNPEFF_TRANSCRIPT_ID" {
			transIdx = i
		}
	}

	if geneIdx == -1 && transIdx == -1 {
		return "", fmt.Errorf("neither SNPEFF_GENE_NAME nor SNPEFF_TRANSCRIPT_ID found")
	}

	// ----------------------------- Read all rows to compare gene/transcript notation -------------------------- //

	fmt.Println("Comparing gene/transcript names in variant file against ones in description file ...")

	var allRows [][]string
	genesInVariants := make(map[string]struct{})
	transInVariants := make(map[string]struct{})

	readBar := utils.NewBar(-1, "reading rows", progressbar.OptionThrottle(65*time.Millisecond))
	for innerScanner.Scan() {
		fields := strings.Split(innerScanner.Text(), "\t")
		allRows = append(allRows, fields)

		if geneIdx >= 0 && geneIdx < len(fields) {
			genesInVariants[fields[geneIdx]] = struct{}{}
		}
		if transIdx >= 0 && transIdx < len(fields) {
			transInVariants[fields[transIdx]] = struct{}{}
		}
		if err := readBar.Add(1); err != nil {
			return "", err
		}
	}
	if err := innerScanner.Err(); err != nil {
		return "", fmt.Errorf("reading %s: %w", variantFile, err)
	}
	if err := readBar.Finish(); err != nil {
		return "", err
	}

	// Count overlaps with the description map
	geneOverlap := 0
	for g := range genesInVariants {
		if _, ok := geneDesc[g]; ok {
			geneOverlap++
		}
	}

	transOverlap := 0
	for t := range transInVariants {
		if _, ok := geneDesc[t]; ok {
			transOverlap++
		}
	}

	// Decide lookup strategy, mirroring the Python priority logic
	var useGeneIdx int
	switch {
	case geneOverlap > 0:
		fmt.Println("YOUR GENE DESCRIPTION FILE HAS GENE NAMES ... using SNPEFF_GENE_NAME ...")
		useGeneIdx = geneIdx
	case transOverlap > 0:
		fmt.Println("YOUR GENE DESCRIPTION FILE HAS TRANSCRIPT NAMES ... using SNPEFF_TRANSCRIPT_ID ...")
		useGeneIdx = transIdx
	default:
		fmt.Printf("YOUR GENE_DESCRIPTION FILE %s HAS GENES THAT ARE IN A DIFFERENT FORMAT TO THE FORMAT OF YOUR VCF GENES ...\n", desc)
		return "", fmt.Errorf("no overlap between variant gene/transcript IDs and description file keys")
	}

	// ----------------------------------------------- Write output -------------------------------------------- //

	fmt.Printf("\nWriting output to %s\n\n", outputFileName)

	out, err := os.Create(outputFileName)
	if err != nil {
		return "", err
	}
	closed := false
	defer func() {
		if !closed {
			out.Close()
		}
	}()

	writer := bufio.NewWriter(out)

	if _, err := writer.WriteString(headerLine + "\tGENE_DESC\n"); err != nil {
		return "", fmt.Errorf("writing header to %s: %w", outputFileName, err)
	}
	writeBar := utils.NewBar(int64(len(allRows)), "writing output", progressbar.OptionThrottle(65*time.Millisecond))
	for _, fields := range allRows {
		description := "NA"

		if useGeneIdx >= 0 && useGeneIdx < len(fields) {
			if d, ok := geneDesc[fields[useGeneIdx]]; ok {
				description = d
			}
		}

		fields = append(fields, description)
		if _, err := writer.WriteString(strings.Join(fields, "\t") + "\n"); err != nil {
			return "", fmt.Errorf("writing to %s: %w", outputFileName, err)
		}
		_ = writeBar.Add(1)
	}
	_ = writeBar.Finish()

	if err := writer.Flush(); err != nil {
		return "", fmt.Errorf("flushing %s: %w", outputFileName, err)
	}
	closed = true
	if err := out.Close(); err != nil {
		return "", fmt.Errorf("closing %s: %w", outputFileName, err)
	}

	return outputFileName, nil
}

// readPrgBlastFile reads a PRG BLAST top-hits TSV keyed by QseqID.
func readPrgBlastFile(prgBlastFile string) (map[string]prgEntry, error) {
	prgFile, err := os.Open(prgBlastFile)
	if err != nil {
		return nil, fmt.Errorf("failed to open PRG blast file %s: %w", prgBlastFile, err)
	}
	defer prgFile.Close()

	scanner := bufio.NewScanner(prgFile)
	scanner.Buffer(make([]byte, 0, initialTSVBufBytes), maxTSVLineBytes)

	if !scanner.Scan() {
		if err := scanner.Err(); err != nil {
			return nil, fmt.Errorf("reading PRG blast file %s: %w", prgBlastFile, err)
		}
		return nil, fmt.Errorf("PRG blast file %s is empty", prgBlastFile)
	}

	prgHeaders := strings.Split(scanner.Text(), "\t")

	qseqIdx := -1
	percIdentIdx := -1
	lengthIdx := -1
	qlenIdx := -1
	evalIdx := -1

	for i, h := range prgHeaders {
		switch h {
		case "QseqID":
			qseqIdx = i
		case "PercIdent":
			percIdentIdx = i
		case "Length":
			lengthIdx = i
		case "Qlen":
			qlenIdx = i
		case "Eval":
			evalIdx = i
		}
	}

	missingCols := []string{}
	if qseqIdx == -1 {
		missingCols = append(missingCols, "QseqID")
	}
	if percIdentIdx == -1 {
		missingCols = append(missingCols, "PercIdent")
	}
	if lengthIdx == -1 {
		missingCols = append(missingCols, "Length")
	}
	if qlenIdx == -1 {
		missingCols = append(missingCols, "Qlen")
	}
	if evalIdx == -1 {
		missingCols = append(missingCols, "Eval")
	}
	if len(missingCols) > 0 {
		return nil, fmt.Errorf("PRG blast file missing required columns: %s", strings.Join(missingCols, ", "))
	}

	maxIdx := max(qseqIdx, percIdentIdx, lengthIdx, qlenIdx, evalIdx)
	prgMap := make(map[string]prgEntry)

	for scanner.Scan() {
		fields := strings.Split(scanner.Text(), "\t")
		if len(fields) <= maxIdx {
			continue
		}

		qseqID := fields[qseqIdx]
		qlenMatchLen := fields[lengthIdx] + "/" + fields[qlenIdx]

		prgMap[qseqID] = prgEntry{
			percIdent:    fields[percIdentIdx],
			qlenMatchLen: qlenMatchLen,
			eval:         fields[evalIdx],
		}
	}
	if err := scanner.Err(); err != nil {
		return nil, fmt.Errorf("reading PRG blast file %s: %w", prgBlastFile, err)
	}

	return prgMap, nil
}

func AddPrg(variants []string, prgBlastFile string, bsaseq bool) (error, []string) {
	fmt.Println("Variants: ", variants)
	fmt.Println("PRG Blast File: ", prgBlastFile)

	// ========================================== Read PRG blast file ============================================= //
	fmt.Printf("Reading PRG blast file: %s ...............................\n", prgBlastFile)

	prgMap, err := readPrgBlastFile(prgBlastFile)
	if err != nil {
		return err, nil
	}

	fmt.Printf("Loaded %d PRG entries\n-------------------------------------------------\n\n", len(prgMap))

	// ============================================ Process variant files ========================================== //

	var prgTsvFiles []string

	for _, variantFile := range variants {
		outputFileName, err := addPrgToFile(variantFile, prgMap, bsaseq)
		if err != nil {
			return err, nil
		}
		prgTsvFiles = append(prgTsvFiles, outputFileName)
		fmt.Printf("\nCreated: %s\n", outputFileName)
	}

	return nil, prgTsvFiles
}

func addPrgToFile(variantFile string, prgMap map[string]prgEntry, bsaseq bool) (string, error) {
	var snpEffTsv io.Reader
	var outputFileName string

	// -------------------------------------------- Input detection ------------------------------------------- //

	if strings.HasSuffix(variantFile, ".tsv") || strings.HasSuffix(variantFile, ".txt") {
		fmt.Printf("Processing tsv file: %s\n\n", variantFile)

		f, err := os.Open(variantFile)
		if err != nil {
			return "", fmt.Errorf("failed to open %s: %w", variantFile, err)
		}
		defer f.Close()

		snpEffTsv = f
		outputFileName = strings.TrimSuffix(strings.TrimSuffix(variantFile, ".tsv"), ".txt") + "_PRG.tsv"

	} else if strings.HasSuffix(variantFile, ".vcf") || strings.HasSuffix(variantFile, ".vcf.gz") {
		fmt.Printf("Processing vcf file: %s\n\n", variantFile)
		fmt.Println("Converting VCF to table ...")

		var variantTsvFile string
		if strings.HasSuffix(variantFile, ".vcf") {
			variantTsvFile = strings.TrimSuffix(variantFile, ".vcf") + ".tsv"
		} else {
			variantTsvFile = strings.TrimSuffix(variantFile, ".vcf.gz") + ".tsv"
		}

		var vtCmdStr string
		if bsaseq {
			vtCmdStr = fmt.Sprintf(
				`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -GF AD -GF DP -GF GQ -F EFF -O %s`,
				variantFile, variantTsvFile)
		} else {
			vtCmdStr = fmt.Sprintf(
				`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -F EFF -O %s`,
				variantFile, variantTsvFile)
		}

		if err := utils.RunBashCmdVerbose(vtCmdStr); err != nil {
			return "", err
		}

		sErr, splitFile := splitEffColumns(variantTsvFile)
		if sErr != nil {
			return "", sErr
		}

		f, err := os.Open(splitFile)
		if err != nil {
			return "", fmt.Errorf("failed to open %s: %w", splitFile, err)
		}
		defer f.Close()

		snpEffTsv = f
		outputFileName = strings.TrimSuffix(splitFile, ".tsv") + "_PRG.tsv"

	} else {
		return "", fmt.Errorf("invalid variant file format: %s", variantFile)
	}

	// ----------------------------------------- Check variant file header ------------------------------------ //

	innerScanner := bufio.NewScanner(snpEffTsv)
	innerScanner.Buffer(make([]byte, 0, initialTSVBufBytes), maxTSVLineBytes)

	if !innerScanner.Scan() {
		if err := innerScanner.Err(); err != nil {
			return "", fmt.Errorf("reading %s: %w", variantFile, err)
		}
		return "", fmt.Errorf("file %s is empty", variantFile)
	}

	headerLine := innerScanner.Text()
	headers := strings.Split(headerLine, "\t")

	geneIdx := -1
	transIdx := -1

	for i, h := range headers {
		if h == "SNPEFF_GENE_NAME" {
			geneIdx = i
		}
		if h == "SNPEFF_TRANSCRIPT_ID" {
			transIdx = i
		}
	}

	if geneIdx == -1 && transIdx == -1 {
		return "", fmt.Errorf("neither SNPEFF_GENE_NAME nor SNPEFF_TRANSCRIPT_ID found in %s", variantFile)
	}

	// ----------------------------- Read all rows and collect gene/transcript sets ---------------------------- //

	fmt.Println("Comparing gene/transcript names in variant file against PRG file ...")

	var allRows [][]string
	genesInVariants := make(map[string]struct{})
	transInVariants := make(map[string]struct{})

	readBar := utils.NewBar(-1, "reading rows", progressbar.OptionThrottle(65*time.Millisecond))
	for innerScanner.Scan() {
		fields := strings.Split(innerScanner.Text(), "\t")
		allRows = append(allRows, fields)

		if geneIdx >= 0 && geneIdx < len(fields) {
			genesInVariants[fields[geneIdx]] = struct{}{}
		}
		if transIdx >= 0 && transIdx < len(fields) {
			transInVariants[fields[transIdx]] = struct{}{}
		}
		_ = readBar.Add(1)
	}
	if err := innerScanner.Err(); err != nil {
		return "", fmt.Errorf("reading %s: %w", variantFile, err)
	}
	_ = readBar.Finish()

	// ----------------------------- Check overlap and decide lookup column ------------------------------------ //

	geneOverlap := 0
	for g := range genesInVariants {
		if _, ok := prgMap[g]; ok {
			geneOverlap++
		}
	}

	transOverlap := 0
	for t := range transInVariants {
		if _, ok := prgMap[t]; ok {
			transOverlap++
		}
	}

	var useIdx int
	switch {
	case geneOverlap > 0:
		fmt.Println("PRG file uses GENE NAMES ... using SNPEFF_GENE_NAME ...")
		useIdx = geneIdx
	case transOverlap > 0:
		fmt.Println("PRG file uses TRANSCRIPT IDs ... using SNPEFF_TRANSCRIPT_ID ...")
		useIdx = transIdx
	default:
		fmt.Println("YOUR PRG FILE GENES ARE IN A DIFFERENT FORMAT TO THE FORMAT OF YOUR VCF GENES ...")
		fmt.Println("Re format your PRG FILE gene names to match those in GATK VCF file ...")
		return "", fmt.Errorf("no overlap between variant gene/transcript IDs and PRG QseqID")
	}

	// ----------------------------------------------- Write output ------------------------------------------- //

	out, err := os.Create(outputFileName)
	if err != nil {
		return "", err
	}
	closed := false
	defer func() {
		if !closed {
			out.Close()
		}
	}()

	writer := bufio.NewWriter(out)

	if _, err := writer.WriteString(headerLine + "\tPercIdent\tQLEN/MATCH_LEN\tEval\n"); err != nil {
		return "", fmt.Errorf("writing header to %s: %w", outputFileName, err)
	}

	fmt.Printf("\nWriting output to %s\n\n", outputFileName)

	writeBar := utils.NewBar(int64(len(allRows)), "writing output", progressbar.OptionThrottle(65*time.Millisecond))
	for _, fields := range allRows {
		percIdent := "0"
		qlenMatchLen := "0"
		eval := "0"

		if useIdx >= 0 && useIdx < len(fields) {
			if entry, ok := prgMap[fields[useIdx]]; ok {
				percIdent = entry.percIdent
				qlenMatchLen = entry.qlenMatchLen
				eval = entry.eval
			}
		}

		fields = append(fields, percIdent, qlenMatchLen, eval)
		if _, err := writer.WriteString(strings.Join(fields, "\t") + "\n"); err != nil {
			return "", fmt.Errorf("writing to %s: %w", outputFileName, err)
		}
		_ = writeBar.Add(1)
	}
	_ = writeBar.Finish()

	if err := writer.Flush(); err != nil {
		return "", fmt.Errorf("flushing %s: %w", outputFileName, err)
	}
	closed = true
	if err := out.Close(); err != nil {
		return "", fmt.Errorf("closing %s: %w", outputFileName, err)
	}

	return outputFileName, nil
}

func inputDetection(variantFile string, bsaseq bool) (error, string, string) {
	fmt.Println("Variants: ", variantFile)
	// -------------------------------------------- Input detection ------------------------------------------- //
	var snpEffTsv string
	var outputFileName string
	if strings.HasSuffix(variantFile, ".tsv") || strings.HasSuffix(variantFile, ".txt") {
		fmt.Printf("Processing tsv file: %s\n\n", variantFile)
		snpEffTsv = variantFile
		outputFileName = strings.TrimSuffix(strings.TrimSuffix(variantFile, ".tsv"), ".txt") + "_SUPER_VCF.tsv"

	} else if strings.HasSuffix(variantFile, ".vcf") || strings.HasSuffix(variantFile, ".vcf.gz") {
		fmt.Printf("Processing vcf file: %s\n\n", variantFile)
		fmt.Println("Converting VCF to table ...")

		var variantTsvFile string
		if strings.HasSuffix(variantFile, ".vcf") {
			variantTsvFile = strings.TrimSuffix(variantFile, ".vcf") + ".tsv"
		} else {
			variantTsvFile = strings.TrimSuffix(variantFile, ".vcf.gz") + ".tsv"
		}

		var vtCmdStr string
		if bsaseq {
			vtCmdStr = fmt.Sprintf(
				`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -GF AD -GF DP -GF GQ -F EFF -O %s`,
				variantFile, variantTsvFile)
		} else {
			vtCmdStr = fmt.Sprintf(
				`gatk VariantsToTable -V %s -F CHROM -F POS -F REF -F ALT -F QUAL -F TYPE -GF GT -F EFF -O %s`,
				variantFile, variantTsvFile)
		}

		if err := utils.RunBashCmdVerbose(vtCmdStr); err != nil {
			return err, "", ""
		}

		sErr, splitFile := splitEffColumns(variantTsvFile)
		if sErr != nil {
			return sErr, "", ""
		}

		snpEffTsv = splitFile
		outputFileName = strings.TrimSuffix(splitFile, ".tsv") + "_SUPER_VCF.tsv"

	} else {
		return fmt.Errorf("invalid variant file format: %s", variantFile), "", ""
	}

	return nil, snpEffTsv, outputFileName
}

// readGeneDescriptions reads a gene_id<TAB>description file.
func readGeneDescriptions(desc string) (map[string]string, error) {
	descFile, err := os.Open(desc)
	if err != nil {
		return nil, fmt.Errorf("failed to open description file %s: %w", desc, err)
	}
	defer descFile.Close()

	descScanner := bufio.NewScanner(descFile)
	descScanner.Buffer(make([]byte, 0, initialTSVBufBytes), maxTSVLineBytes)

	geneDesc := make(map[string]string)
	for descScanner.Scan() {
		fields := strings.Split(descScanner.Text(), "\t")
		if len(fields) < 2 {
			return nil, fmt.Errorf("description file %s invalid format", desc)
		}
		geneDesc[fields[0]] = fields[1]
	}
	if err := descScanner.Err(); err != nil {
		return nil, fmt.Errorf("reading description file %s: %w", desc, err)
	}
	return geneDesc, nil
}

// ValidateSuperVcfInputs checks that the snpEff database is available and that
// any supplied description or PRG BLAST files can be opened and parsed. Call
// this before a long-running pipeline so bad annotation inputs fail fast.
func ValidateSuperVcfInputs(db, desc, prgBlastFile string) error {
	if db == "" {
		return fmt.Errorf("a snpEff database is required: pass --database")
	}
	if desc != "" {
		if _, err := readGeneDescriptions(desc); err != nil {
			return err
		}
	}
	if prgBlastFile != "" {
		if _, err := readPrgBlastFile(prgBlastFile); err != nil {
			return err
		}
	}
	if _, _, err := snpEffPaths(); err != nil {
		return err
	}
	if err := checkSnpEffDB(db); err != nil {
		return err
	}
	return nil
}

// CreateSuperVcf runs snpEff on the variants and adds PRG hits (when
// prgBlastFile is non-empty) and gene descriptions (when desc is non-empty).
// When either optional file is omitted, its columns are still written (so the
// table layout never changes) using default placeholder values.
func CreateSuperVcf(variants []string, db string, bsaseq bool, desc string, prgBlastFile string) (error, []string) {
	fmt.Println("Variants: ", variants)

	// Both sidecar files are optional. When given, read and validate them before
	// snpEff runs so a bad path or format fails fast instead of after the slow step.
	var geneDesc map[string]string
	if desc == "" {
		fmt.Print("No --gene-description-tsv given: skipping gene descriptions (Description column will be NA)\n\n")
	} else {
		fmt.Printf("Reading description file: %s ...............................\n", desc)
		var dErr error
		geneDesc, dErr = readGeneDescriptions(desc)
		if dErr != nil {
			return dErr, nil
		}
		fmt.Printf("Loaded %d gene descriptions\n-------------------------------------------------\n\n", len(geneDesc))
	}

	var prgMap map[string]prgEntry
	if prgBlastFile == "" {
		fmt.Print("No --prg given: skipping PRG hits (PRG columns will be 0)\n\n")
	} else {
		fmt.Printf("Reading PRG blast file: %s ...............................\n", prgBlastFile)
		var pErr error
		prgMap, pErr = readPrgBlastFile(prgBlastFile)
		if pErr != nil {
			return pErr, nil
		}
		fmt.Printf("Loaded %d PRG entries\n-------------------------------------------------\n\n", len(prgMap))
	}

	// =============================================== Run SnpEff =================================================== //
	fmt.Println("Running SnpEff ...")
	err, snpEffTsvFiles, _ := RunSnpEff(variants, db, bsaseq)

	if err != nil {
		fmt.Printf("SnpEff failed with error: %s\n...", err)
		return err, []string{}
	}

	//============================================== Adding Desc and PRGs =========================================== //

	var prgTsvFiles []string

	for _, snpEffTsvFile := range snpEffTsvFiles {
		outputFileName, err := annotateSuperVcfFile(snpEffTsvFile, geneDesc, prgMap)
		if err != nil {
			return err, nil
		}
		prgTsvFiles = append(prgTsvFiles, outputFileName)
		fmt.Printf("\nCreated: %s\n", outputFileName)
	}

	return nil, prgTsvFiles
}

func annotateSuperVcfFile(snpEffTsvFile string, geneDesc map[string]string, prgMap map[string]prgEntry) (string, error) {
	outputFileName := strings.TrimSuffix(strings.TrimSuffix(snpEffTsvFile, ".tsv"), ".txt") + "_SUPER_VCF.tsv"
	snpEffTsv, err := os.Open(snpEffTsvFile)
	if err != nil {
		return "", fmt.Errorf("failed to open %s: %w", snpEffTsvFile, err)
	}
	defer snpEffTsv.Close()

	// ----------------------------------------- Check variant file header ------------------------------------ //

	innerScanner := bufio.NewScanner(snpEffTsv)
	innerScanner.Buffer(make([]byte, 0, initialTSVBufBytes), maxTSVLineBytes)

	if !innerScanner.Scan() {
		if err := innerScanner.Err(); err != nil {
			return "", fmt.Errorf("reading %s: %w", snpEffTsvFile, err)
		}
		return "", fmt.Errorf("file %s is empty", snpEffTsvFile)
	}

	headerLine := innerScanner.Text()
	headers := strings.Split(headerLine, "\t")

	geneIdx := -1
	transIdx := -1

	for i, h := range headers {
		if h == "SNPEFF_GENE_NAME" {
			geneIdx = i
		}
		if h == "SNPEFF_TRANSCRIPT_ID" {
			transIdx = i
		}
	}

	if geneIdx == -1 && transIdx == -1 {
		return "", fmt.Errorf("neither SNPEFF_GENE_NAME nor SNPEFF_TRANSCRIPT_ID found in %s", snpEffTsvFile)
	}

	// ----------------------------- Read all rows and collect gene/transcript sets ---------------------------- //

	fmt.Println("Comparing gene/transcript names in variant file against sidecar files ...")

	var allRows [][]string
	genesInVariants := make(map[string]struct{})
	transInVariants := make(map[string]struct{})

	readBar := utils.NewBar(-1, "reading rows", progressbar.OptionThrottle(65*time.Millisecond))
	for innerScanner.Scan() {
		fields := strings.Split(innerScanner.Text(), "\t")
		allRows = append(allRows, fields)

		if geneIdx >= 0 && geneIdx < len(fields) {
			genesInVariants[fields[geneIdx]] = struct{}{}
		}
		if transIdx >= 0 && transIdx < len(fields) {
			transInVariants[fields[transIdx]] = struct{}{}
		}
		_ = readBar.Add(1)
	}
	if err := innerScanner.Err(); err != nil {
		return "", fmt.Errorf("reading %s: %w", snpEffTsvFile, err)
	}
	_ = readBar.Finish()

	// ----------------------------- Check overlap and decide lookup column ------------------------------------ //

	prgGeneOverlap := 0
	descGeneOverlap := 0
	for g := range genesInVariants {
		if prgMap != nil {
			if _, ok := prgMap[g]; ok {
				prgGeneOverlap++
			}
		}
		if geneDesc != nil {
			if _, ok := geneDesc[g]; ok {
				descGeneOverlap++
			}
		}
	}

	prgTransOverlap := 0
	descTransOverlap := 0
	for t := range transInVariants {
		if prgMap != nil {
			if _, ok := prgMap[t]; ok {
				prgTransOverlap++
			}
		}
		if geneDesc != nil {
			if _, ok := geneDesc[t]; ok {
				descTransOverlap++
			}
		}
	}

	prgIdx := -1 // -1: no PRG file, every row gets default values
	switch {
	case prgMap == nil:
	case prgGeneOverlap > 0:
		fmt.Println("PRG file uses GENE NAMES ... using SNPEFF_GENE_NAME ...")
		prgIdx = geneIdx
	case prgTransOverlap > 0:
		fmt.Println("PRG file uses TRANSCRIPT IDs ... using SNPEFF_TRANSCRIPT_ID ...")
		prgIdx = transIdx
	default:
		fmt.Println("YOUR PRG FILE GENES ARE IN A DIFFERENT FORMAT TO THE FORMAT OF YOUR VCF GENES ...")
		fmt.Println("Re format your PRG FILE gene names to match those in GATK VCF file ...")
		return "", fmt.Errorf("no overlap between variant gene/transcript IDs and PRG QseqID")
	}

	descIdx := -1 // -1: no description file, every row gets NA
	switch {
	case geneDesc == nil:
	case descGeneOverlap > 0:
		fmt.Println("Description file uses GENE NAMES ... using SNPEFF_GENE_NAME ...")
		descIdx = geneIdx
	case descTransOverlap > 0:
		fmt.Println("Description file uses TRANSCRIPT IDs ... using SNPEFF_TRANSCRIPT_ID ...")
		descIdx = transIdx
	default:
		fmt.Println("YOUR Description FILE GENES ARE IN A DIFFERENT FORMAT TO THE FORMAT OF YOUR VCF GENES ...")
		fmt.Println("Re format your Description FILE gene names to match those in GATK VCF file ...")
		return "", fmt.Errorf("no overlap between variant gene/transcript IDs and description file IDs")
	}

	// ----------------------------------------------- Write output ------------------------------------------- //

	out, err := os.Create(outputFileName)
	if err != nil {
		return "", err
	}
	closed := false
	defer func() {
		if !closed {
			out.Close()
		}
	}()

	writer := bufio.NewWriter(out)

	if _, err := writer.WriteString(headerLine + "\tPercIdent\tQLEN/MATCH_LEN\tEval\tDescription\n"); err != nil {
		return "", fmt.Errorf("writing header to %s: %w", outputFileName, err)
	}

	fmt.Printf("\nWriting output to %s\n\n", outputFileName)

	writeBar := utils.NewBar(int64(len(allRows)), "writing output", progressbar.OptionThrottle(65*time.Millisecond))
	for _, fields := range allRows {
		percIdent := "0"
		qlenMatchLen := "0"
		eval := "0"
		description := "NA"

		if prgIdx >= 0 && prgIdx < len(fields) {
			if entry, ok := prgMap[fields[prgIdx]]; ok {
				percIdent = entry.percIdent
				qlenMatchLen = entry.qlenMatchLen
				eval = entry.eval
			}
		}

		if descIdx >= 0 && descIdx < len(fields) {
			if d, ok := geneDesc[fields[descIdx]]; ok {
				description = d
			}
		}

		fields = append(fields, percIdent, qlenMatchLen, eval, description)
		if _, err := writer.WriteString(strings.Join(fields, "\t") + "\n"); err != nil {
			return "", fmt.Errorf("writing to %s: %w", outputFileName, err)
		}
		_ = writeBar.Add(1)
	}
	_ = writeBar.Finish()

	if err := writer.Flush(); err != nil {
		return "", fmt.Errorf("flushing %s: %w", outputFileName, err)
	}
	closed = true
	if err := out.Close(); err != nil {
		return "", fmt.Errorf("closing %s: %w", outputFileName, err)
	}

	return outputFileName, nil
}
