package annotation

import (
	"bufio"
	"bytes"
	"crypto/sha256"
	"encoding/hex"
	"fmt"
	"io"

	"github.com/gmaffy/genome-whisperer/utils"

	"os"
	"os/exec"
	"path/filepath"
	"strconv"
	"strings"
)

const (
	initialTSVBufBytes = 1024 * 1024
	maxTSVLineBytes    = 100 * 1024 * 1024
)

// configDeclaresDB reports whether snpEff.config declares "<db>.genome" and
// returns the configured data directory (defaulting to <snpEffDir>/data).
func inspectSnpEffConfig(snpEffDir, configPath, db string) (declared bool, dataDir string, err error) {
	dataDir = filepath.Join(snpEffDir, "data")
	f, err := os.Open(configPath)
	if err != nil {
		return false, dataDir, fmt.Errorf("opening snpEff config %s: %w", configPath, err)
	}
	defer f.Close()

	wantKey := db + ".genome"
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 0, 64*1024), 4*1024*1024)
	for sc.Scan() {
		line := strings.TrimSpace(sc.Text())
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		if idx := strings.IndexAny(line, ":="); idx >= 0 {
			key := strings.TrimSpace(line[:idx])
			val := strings.TrimSpace(line[idx+1:])
			switch key {
			case wantKey:
				declared = true
			case "data.dir", "data_dir":
				if val != "" {
					if strings.HasPrefix(val, "~/") {
						if home, hErr := os.UserHomeDir(); hErr == nil {
							val = filepath.Join(home, val[2:])
						}
					}
					if !filepath.IsAbs(val) {
						val = filepath.Join(snpEffDir, val)
					}
					dataDir = val
				}
			}
		}
	}
	if sErr := sc.Err(); sErr != nil {
		return false, dataDir, fmt.Errorf("reading snpEff config %s: %w", configPath, sErr)
	}
	return declared, dataDir, nil
}

// checkSnpEffDBWithConfig queries `snpEff -c <configPath> databases` without
// shell interpolation and confirms an exact first-column match for db.
func checkSnpEffDBWithConfig(configPath, db string) error {
	args := []string{"databases"}
	if configPath != "" {
		args = []string{"-c", configPath, "databases"}
	}
	cmd := exec.Command("snpEff", args...)
	var stdoutBuf, stderrBuf bytes.Buffer
	cmd.Stdout = &stdoutBuf
	cmd.Stderr = &stderrBuf

	if err := cmd.Run(); err != nil {
		errMsg := strings.TrimSpace(stderrBuf.String())
		if errMsg != "" {
			return fmt.Errorf("running snpEff databases: %w (%s)", err, errMsg)
		}
		return fmt.Errorf("running snpEff databases: %w", err)
	}

	sc := bufio.NewScanner(&stdoutBuf)
	for sc.Scan() {
		fields := strings.Fields(sc.Text())
		if len(fields) > 0 && fields[0] == db {
			return nil
		}
	}
	if err := sc.Err(); err != nil {
		return fmt.Errorf("scanning snpEff databases output: %w", err)
	}
	return fmt.Errorf("database %q not found in snpEff databases output", db)
}

// validateSnpEffDB verifies that db is both built on disk (snpEffectPredictor.bin
// exists) and known to snpEff. Checking snpEffectPredictor.bin first catches
// databases whose previous build failed after registering in snpEff.config, and
// avoids starting a JVM at all for locally built custom databases.
func validateSnpEffDB(snpEffDir, configPath, db string) error {
	declared, dataDir, err := inspectSnpEffConfig(snpEffDir, configPath, db)
	if err != nil {
		return err
	}

	predictorPath := filepath.Join(dataDir, db, "snpEffectPredictor.bin")
	built := dbIsBuilt(snpEffDir, db)
	if !built {
		if _, sErr := os.Stat(predictorPath); sErr == nil {
			built = true
		}
	}
	if !built {
		if declared {
			return fmt.Errorf("snpEff database %q is declared in %s but not built (missing %s); run CreateSnpEffDB first",
				db, configPath, predictorPath)
		}
		return fmt.Errorf("snpEff database %q is not built (missing %s); build it with CreateSnpEffDB or download it with 'snpEff download %s'",
			db, predictorPath, db)
	}

	if declared {
		return nil
	}
	return checkSnpEffDBWithConfig(configPath, db)
}

func checkSnpEffDB(db string) error {
	snpEffDir, configPath, err := snpEffPaths()
	if err != nil {
		return err
	}
	return validateSnpEffDB(snpEffDir, configPath, db)
}

// RunSnpEff annotates vcfs with snpEff using default SnpEffOptions (for BSAseq).
func RunSnpEff(vcfs []string, db string, bsaseq bool) ([]string, []string, error) {
	return RunSnpEffWithOptions(vcfs, db, SnpEffOptions{BSAseq: bsaseq})
}

// RunSnpEffWithOptions validates the snpEff database and annotates vcfs using
// opts, returning the generated EFF-split TSV paths and indexed .snpEff.vcf.gz
// paths.
func RunSnpEffWithOptions(vcfs []string, db string, opts SnpEffOptions) ([]string, []string, error) {
	snpEffDir, configPath, err := snpEffPaths()
	if err != nil {
		return nil, nil, err
	}

	fmt.Printf("Checking if database %s is installed ...\n\n", db)
	if dbErr := validateSnpEffDB(snpEffDir, configPath, db); dbErr != nil {
		fmt.Printf("Database check failed for %s: %v\n\n", db, dbErr)
		dbDir := filepath.Join(snpEffDir, "data")
		if dbs, dataErr := os.ReadDir(dbDir); dataErr == nil {
			fmt.Printf("Locally present database directories:\n\n")
			for _, dir := range dbs {
				if dir.IsDir() && dbIsBuilt(snpEffDir, dir.Name()) {
					fmt.Printf("  %s\n", dir.Name())
				}
			}
			fmt.Printf("\n")
		}
		return nil, nil, dbErr
	}
	fmt.Printf("DATABASE FOUND: %s\n", db)

	return runSnpEffWithConfig(vcfs, db, snpEffDir, configPath, opts)
}

// buildSnpEffArgs constructs the argv for standard VCF 4.2+ INFO/ANN snpEff
// annotation (without deprecated -o gatk).
func buildSnpEffArgs(configPath, statsHtml, db, vcf string, opts SnpEffOptions) []string {
	args := []string{"-c", configPath}
	if opts.NoStats || statsHtml == "" {
		args = append(args, "-noStats")
	} else {
		args = append(args, "-stats", statsHtml)
	}
	args = append(args, "-noLog")
	if opts.Canonical {
		args = append(args, "-canon")
	}
	if opts.UpDownStreamLen > 0 {
		args = append(args, "-ud", strconv.Itoa(opts.UpDownStreamLen))
	}
	if opts.Verbose {
		args = append(args, "-v")
	}
	args = append(args, db, vcf)
	return args
}

func snpEffEnvWithDefaultHeap(baseEnv []string, defaultHeapGB int) []string {
	for _, kv := range baseEnv {
		if (strings.HasPrefix(kv, "_JAVA_OPTIONS=") || strings.HasPrefix(kv, "JAVA_TOOL_OPTIONS=")) &&
			strings.Contains(kv, "-Xmx") {
			return baseEnv
		}
	}
	if defaultHeapGB < 2 {
		defaultHeapGB = 4
	}
	return append(append([]string(nil), baseEnv...), fmt.Sprintf("_JAVA_OPTIONS=-Xmx%dg", defaultHeapGB))
}

// annotationTableSchema is folded into every reuse fingerprint. Bump it whenever
// the layout or content of .snpEff_EFF.tsv or _SUPER_VCF.tsv changes, so
// outputs written by an older binary are regenerated instead of reused.
const annotationTableSchema = "snpeff-ann-table/v5"

// fingerprintFile adds path's identity (name, size, mtime) to h. A missing
// file is recorded as such so that creating it later changes the fingerprint.
func fingerprintFile(h io.Writer, label, path string) {
	if path == "" {
		fmt.Fprintf(h, "%s\t-\n", label)
		return
	}
	info, err := os.Stat(path)
	if err != nil {
		fmt.Fprintf(h, "%s\t%s\tmissing\n", label, path)
		return
	}
	fmt.Fprintf(h, "%s\t%s\t%d\t%d\n", label, path, info.Size(), info.ModTime().UnixNano())
}

func snpEffRunFingerprint(vcf, snpEffDir, configPath, db string, opts SnpEffOptions) (string, error) {
	if _, err := os.Stat(vcf); err != nil {
		return "", err
	}
	h := sha256.New()
	fmt.Fprintf(h, "schema\t%s\n", annotationTableSchema)
	fingerprintFile(h, "vcf", vcf)
	fmt.Fprintf(h, "db\t%s\t%t\tcanon=%t\tud=%d\tnostats=%t\n",
		db, opts.BSAseq, opts.Canonical, opts.UpDownStreamLen, opts.NoStats)
	fingerprintFile(h, "config", configPath)

	_, dataDir, _ := inspectSnpEffConfig(snpEffDir, configPath, db)
	for _, p := range []string{
		filepath.Join(snpEffDir, "data", db, "snpEffectPredictor.bin"),
		filepath.Join(dataDir, db, "snpEffectPredictor.bin"),
	} {
		if _, pErr := os.Stat(p); pErr == nil {
			fingerprintFile(h, "pred", p)
			break
		}
	}
	return hex.EncodeToString(h.Sum(nil)), nil
}

// superVcfFingerprint identifies the inputs of one _SUPER_VCF.tsv: the split
// snpEff table plus the optional description and PRG BLAST sidecars.
func superVcfFingerprint(effTsv, descPath, prgPath string) string {
	h := sha256.New()
	fmt.Fprintf(h, "schema\t%s\n", annotationTableSchema)
	fingerprintFile(h, "eff", effTsv)
	fingerprintFile(h, "desc", descPath)
	fingerprintFile(h, "prg", prgPath)
	return hex.EncodeToString(h.Sum(nil))
}

// markerMatches reports whether marker records wantFP and every output exists
// and is non-empty.
func markerMatches(marker, wantFP string, outputs ...string) bool {
	if wantFP == "" {
		return false
	}
	recorded, err := os.ReadFile(marker)
	if err != nil || strings.TrimSpace(string(recorded)) != wantFP {
		return false
	}
	for _, f := range outputs {
		if info, sErr := os.Stat(f); sErr != nil || info.Size() == 0 {
			return false
		}
	}
	return true
}

func canReuseSnpEffOutputs(snpEffVcfGz, splitTsv, doneMarker, wantFP string, opts SnpEffOptions) bool {
	if !markerMatches(doneMarker, wantFP, snpEffVcfGz, splitTsv) {
		return false
	}
	if !hasVcfIndex(snpEffVcfGz) {
		return false
	}
	if !opts.SkipVerify {
		if _, err := exec.LookPath("bcftools"); err == nil {
			if vErr := utils.ValidateGvcf(snpEffVcfGz, opts.Verbose, true); vErr != nil {
				return false
			}
		}
	}
	return true
}

// writeMarkerAtomic writes fp to marker via a temporary file and rename, so an
// interrupted write never leaves a truncated marker that could match.
func writeMarkerAtomic(marker, fp string) error {
	tmp := marker + ".tmp"
	if err := os.WriteFile(tmp, []byte(fp+"\n"), 0644); err != nil {
		_ = os.Remove(tmp)
		return err
	}
	if err := os.Rename(tmp, marker); err != nil {
		_ = os.Remove(tmp)
		return err
	}
	return nil
}

// streamSnpEffOneFile runs snpEff on vcf and streams its stdout through a
// single Go pass that writes both the bgzipped, in-memory-indexed annotated
// VCF (snpEffVcfGz) and the split annotation table (splitTsv). No uncompressed
// VCF or raw-EFF table is ever written to disk.
func streamSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv, statsHtml string, opts SnpEffOptions) error {
	args := buildSnpEffArgs(configPath, statsHtml, db, vcf, opts)
	heapGB := opts.HeapGB
	if heapGB <= 0 {
		heapGB = snpEffDefaultHeapGB(utils.AvailableMemGB(), 1)
	}
	fmt.Printf("snpEff %s (streaming -> %s + %s; %d GB heap)\n", strings.Join(args, " "), snpEffVcfGz, splitTsv, heapGB)

	cmd := exec.Command("snpEff", args...)
	cmd.Env = snpEffEnvWithDefaultHeap(os.Environ(), heapGB)

	stdout, err := cmd.StdoutPipe()
	if err != nil {
		return fmt.Errorf("creating snpEff stdout pipe: %w", err)
	}
	stderrBuf := utils.NewLimitedBuffer(snpEffStderrCapBytes)
	if opts.Verbose {
		logW := utils.LogWriter()
		defer logW.Close()
		cmd.Stderr = io.MultiWriter(logW, stderrBuf)
	} else {
		cmd.Stderr = stderrBuf
	}

	if err := cmd.Start(); err != nil {
		return fmt.Errorf("starting snpEff: %w", err)
	}

	commit, abort, streamErr := utils.StreamVCFToBGZFAndTable(
		stdout,
		snpEffVcfGz,
		splitTsv,
		utils.VariantsToTableOptions{
			BSAseq:          opts.BSAseq,
			ShowBar:         true,
			AnnExpand:       appendSplitAnnotation,
			AnnExpandHeader: snpEffAnnHeaders,
		},
	)
	if streamErr != nil {
		_ = cmd.Process.Kill()
		_ = cmd.Wait()
		errMsg := strings.TrimSpace(stderrBuf.String())
		if errMsg != "" {
			return fmt.Errorf("streaming snpEff output: %w (snpEff stderr: %s)", streamErr, errMsg)
		}
		return fmt.Errorf("streaming snpEff output: %w", streamErr)
	}

	if waitErr := cmd.Wait(); waitErr != nil {
		abort()
		errMsg := strings.TrimSpace(stderrBuf.String())
		if errMsg != "" {
			return fmt.Errorf("snpEff failed: %w: %s", waitErr, errMsg)
		}
		return fmt.Errorf("snpEff failed: %w", waitErr)
	}

	return commit(true, opts.Verbose)
}

// snpEffRun describes the per-input result of runSnpEffDetailed.
type snpEffRun struct {
	SplitTsv string // <stem>.snpEff_EFF.tsv
	VcfGz    string // <stem>.snpEff.vcf.gz
	Reused   bool   // outputs were up to date and snpEff did not run
}

func runSnpEffWithConfig(vcfs []string, db, snpEffDir, configPath string, opts SnpEffOptions) ([]string, []string, error) {
	runs, err := runSnpEffDetailed(vcfs, db, snpEffDir, configPath, opts)
	if err != nil {
		return nil, nil, err
	}
	tsvFiles := make([]string, 0, len(runs))
	vcfFiles := make([]string, 0, len(runs))
	for _, r := range runs {
		tsvFiles = append(tsvFiles, r.SplitTsv)
		vcfFiles = append(vcfFiles, r.VcfGz)
	}
	return tsvFiles, vcfFiles, nil
}

func runSnpEffDetailed(vcfs []string, db, snpEffDir, configPath string, opts SnpEffOptions) ([]snpEffRun, error) {
	var runs []snpEffRun
	for _, vcf := range vcfs {
		var stem string
		switch {
		case strings.HasSuffix(vcf, ".vcf.gz"):
			stem = strings.TrimSuffix(vcf, ".vcf.gz")
		case strings.HasSuffix(vcf, ".vcf"):
			stem = strings.TrimSuffix(vcf, ".vcf")
		default:
			return nil, fmt.Errorf("vcf file %q must be in vcf or vcf.gz format", vcf)
		}

		snpEffVcfGz := stem + ".snpEff.vcf.gz"
		splitTsv := stem + ".snpEff_EFF.tsv"
		statsHtml := stem + ".snpEff_summary.html"
		doneMarker := stem + ".snpEff.done"

		fp, fpErr := snpEffRunFingerprint(vcf, snpEffDir, configPath, db, opts)
		if fpErr == nil && canReuseSnpEffOutputs(snpEffVcfGz, splitTsv, doneMarker, fp, opts) {
			fmt.Printf("SnpEff outputs are up to date, reusing: %s and %s\n", snpEffVcfGz, splitTsv)
			runs = append(runs, snpEffRun{SplitTsv: splitTsv, VcfGz: snpEffVcfGz, Reused: true})
			continue
		}
		_ = os.Remove(doneMarker)

		var runErr error
		if workers := maxScatterWorkers(opts, utils.AvailableMemGB()); workers > 1 {
			if contigs, cErr := listIndexedContigs(vcf); cErr == nil {
				if shards := planContigShards(contigs, workers); len(shards) >= 2 {
					runErr = scatterSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv, shards, min(workers, len(shards)), opts)
				} else {
					runErr = streamSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv, statsHtml, opts)
				}
			} else {
				runErr = streamSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv, statsHtml, opts)
			}
		} else {
			runErr = streamSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv, statsHtml, opts)
		}
		if runErr != nil {
			return nil, runErr
		}

		if fpErr == nil {
			if err := writeMarkerAtomic(doneMarker, fp); err != nil {
				fmt.Printf("Warning: could not record snpEff reuse marker %s: %v\n", doneMarker, err)
			}
		}

		runs = append(runs, snpEffRun{SplitTsv: splitTsv, VcfGz: snpEffVcfGz})
	}
	return runs, nil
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

	newHeader := strings.Join(otherHeaders, "\t") + "\t" + strings.Join(snpEffSplitHeaders, "\t")

	outputFileName := effFile + "_EFF.tsv"
	if strings.HasSuffix(effFile, ".tsv") {
		outputFileName = strings.TrimSuffix(effFile, ".tsv") + "_EFF.tsv"
	}
	tmpOutput := outputFileName + ".tmp"
	_ = os.Remove(tmpOutput)

	fmt.Printf("Writing to file: %s ...\n", outputFileName)
	outputFile, err := os.Create(tmpOutput)
	if err != nil {
		return fmt.Errorf("failed to create output file %s: %w", tmpOutput, err), ""
	}
	closed := false
	defer func() {
		if !closed {
			outputFile.Close()
			_ = os.Remove(tmpOutput)
		}
	}()

	writer := bufio.NewWriterSize(outputFile, 1<<20)
	_, err = writer.WriteString(newHeader + "\n")
	if err != nil {
		return fmt.Errorf("failed to write header to output file: %w", err), ""
	}

	lineNum := 1
	var rowBuf []byte
	for scanner.Scan() {
		lineNum++
		line := scanner.Text()
		fields := strings.Split(line, "\t")

		if len(fields) != len(originalHeaders) {
			fmt.Fprintf(os.Stderr, "Warning: Skipping line %d due to inconsistent column count. Expected %d, got %d. Line: %s\n",
				lineNum, len(originalHeaders), len(fields), line)
			continue
		}

		rowBuf = rowBuf[:0]
		for i, fieldVal := range fields {
			if i != effColIndex { // Add all original fields except the "EFF" column
				rowBuf = append(rowBuf, fieldVal...)
				rowBuf = append(rowBuf, '\t')
			}
		}
		rowBuf = appendSplitEFF(rowBuf, []byte(fields[effColIndex]))
		rowBuf = append(rowBuf, '\n')

		_, err = writer.Write(rowBuf)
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
		_ = os.Remove(tmpOutput)
		return fmt.Errorf("failed to close output file %s: %w", outputFileName, err), ""
	}
	if err := os.Rename(tmpOutput, outputFileName); err != nil {
		_ = os.Remove(tmpOutput)
		return fmt.Errorf("failed to rename %s to %s: %w", tmpOutput, outputFileName, err), ""
	}
	return nil, outputFileName
}

func AddDescriptions(variants []string, desc string, bsaseq bool) ([]string, error) {
	fmt.Println("Variants: ", variants)
	fmt.Println("Gene Description File: ", desc)

	// ========================================== Read description file ============================================= //
	fmt.Printf("Reading description file: %s ...............................\n", desc)

	geneDesc, err := readGeneDescriptions(desc)
	if err != nil {
		return nil, err
	}

	fmt.Printf("Loaded %d gene descriptions\n-------------------------------------------------\n\n", len(geneDesc))

	// ============================================ Process variant files =========================================== //

	var descTsvFiles []string

	for _, variantFile := range variants {
		outputFileName, err := addDescriptionsToFile(variantFile, geneDesc, bsaseq)
		if err != nil {
			return nil, err
		}
		descTsvFiles = append(descTsvFiles, outputFileName)
		fmt.Printf("Created: %v\n\n", outputFileName)
	}

	return descTsvFiles, nil
}

func addDescriptionsToFile(variantFile string, geneDesc map[string]string, bsaseq bool) (string, error) {
	inPath, outputFileName, err := resolveEnrichInput(variantFile, "_DESC.tsv", bsaseq)
	if err != nil {
		return "", err
	}
	if err := streamEnrichTsv(inPath, outputFileName, enrichSpec{
		includeDesc: true,
		descHeader:  "Description",
		geneDesc:    geneDesc,
	}); err != nil {
		return "", err
	}
	return outputFileName, nil
}

func AddPrg(variants []string, prgBlastFile string, bsaseq bool) ([]string, error) {
	fmt.Println("Variants: ", variants)
	fmt.Println("PRG Blast File: ", prgBlastFile)

	// ========================================== Read PRG blast file ============================================= //
	fmt.Printf("Reading PRG blast file: %s ...............................\n", prgBlastFile)

	prgMap, err := readPrgBlastFile(prgBlastFile)
	if err != nil {
		return nil, err
	}

	fmt.Printf("Loaded %d PRG entries\n-------------------------------------------------\n\n", len(prgMap))

	// ============================================ Process variant files ========================================== //

	var prgTsvFiles []string

	for _, variantFile := range variants {
		outputFileName, err := addPrgToFile(variantFile, prgMap, bsaseq)
		if err != nil {
			return nil, err
		}
		prgTsvFiles = append(prgTsvFiles, outputFileName)
		fmt.Printf("\nCreated: %s\n", outputFileName)
	}

	return prgTsvFiles, nil
}

func addPrgToFile(variantFile string, prgMap map[string]prgEntry, bsaseq bool) (string, error) {
	inPath, outputFileName, err := resolveEnrichInput(variantFile, "_PRG.tsv", bsaseq)
	if err != nil {
		return "", err
	}
	if err := streamEnrichTsv(inPath, outputFileName, enrichSpec{
		includePrg: true,
		prgMap:     prgMap,
	}); err != nil {
		return "", err
	}
	return outputFileName, nil
}

func resolveEnrichInput(variantFile, outSuffix string, bsaseq bool) (inPath, outputFileName string, err error) {
	switch {
	case strings.HasSuffix(variantFile, ".tsv") || strings.HasSuffix(variantFile, ".txt"):
		fmt.Printf("Processing tsv file: %s\n\n", variantFile)
		inPath = variantFile
		outputFileName = strings.TrimSuffix(strings.TrimSuffix(variantFile, ".tsv"), ".txt") + outSuffix
		return inPath, outputFileName, nil

	case strings.HasSuffix(variantFile, ".vcf") || strings.HasSuffix(variantFile, ".vcf.gz"):
		fmt.Printf("Processing vcf file: %s\n\n", variantFile)
		fmt.Println("Converting VCF to table ...")

		var splitFile string
		if strings.HasSuffix(variantFile, ".vcf") {
			splitFile = strings.TrimSuffix(variantFile, ".vcf") + "_EFF.tsv"
		} else {
			splitFile = strings.TrimSuffix(variantFile, ".vcf.gz") + "_EFF.tsv"
		}

		if err := utils.VariantsToTableFile(variantFile, splitFile, utils.VariantsToTableOptions{
			BSAseq:          bsaseq,
			ShowBar:         true,
			AnnExpand:       appendSplitAnnotation,
			AnnExpandHeader: snpEffAnnHeaders,
		}); err != nil {
			return "", "", err
		}

		return splitFile, strings.TrimSuffix(splitFile, ".tsv") + outSuffix, nil

	default:
		return "", "", fmt.Errorf("invalid variant file format: %s", variantFile)
	}
}

// SuperVcfInputs holds preflight-validated annotation inputs so
// CreateSuperVcfWithInputs can reuse already-parsed sidecars and resolved
// snpEff paths without repeating JVM/file checks after variant calling.
type SuperVcfInputs struct {
	DB         string
	SnpEffDir  string
	ConfigPath string
	GeneDesc   map[string]string
	PrgMap     map[string]prgEntry
	// DescPath and PrgPath are the sidecar files GeneDesc and PrgMap were read
	// from ("" when not supplied); they feed the SuperVCF reuse fingerprint.
	DescPath string
	PrgPath  string
}

// PrepareSuperVcfInputs validates the snpEff database (both declared and built
// on disk) and parses any optional description or PRG BLAST files once up front.
func PrepareSuperVcfInputs(db, desc, prgBlastFile string) (*SuperVcfInputs, error) {
	db = strings.TrimSpace(db)
	if db == "" {
		return nil, fmt.Errorf("a snpEff database is required: pass --database")
	}

	var geneDesc map[string]string
	if desc != "" {
		var err error
		geneDesc, err = readGeneDescriptions(desc)
		if err != nil {
			return nil, err
		}
	}

	var prgMap map[string]prgEntry
	if prgBlastFile != "" {
		var err error
		prgMap, err = readPrgBlastFile(prgBlastFile)
		if err != nil {
			return nil, err
		}
	}

	snpEffDir, configPath, err := snpEffPaths()
	if err != nil {
		return nil, err
	}
	if err := validateSnpEffDB(snpEffDir, configPath, db); err != nil {
		return nil, err
	}

	return &SuperVcfInputs{
		DB:         db,
		SnpEffDir:  snpEffDir,
		ConfigPath: configPath,
		GeneDesc:   geneDesc,
		PrgMap:     prgMap,
		DescPath:   desc,
		PrgPath:    prgBlastFile,
	}, nil
}

// ValidateSuperVcfInputs checks that the snpEff database is built and available
// and that any supplied description or PRG BLAST files can be opened and parsed.
// Call this (or PrepareSuperVcfInputs) before a long-running pipeline so bad
// annotation inputs fail fast.
func ValidateSuperVcfInputs(db, desc, prgBlastFile string) error {
	_, err := PrepareSuperVcfInputs(db, desc, prgBlastFile)
	return err
}

// CreateSuperVcfWithInputs runs snpEff and enriches the resulting variant tables
// using inputs already validated and parsed by PrepareSuperVcfInputs.
//
// Every input VCF gets two super VCF tables, both always written:
//
//	<stem>.snpEff_EFF_SUPER_VCF.tsv          genotypes (<sample>.GT) only
//	<stem>.bsaseq.snpEff_EFF_SUPER_VCF.tsv   plus <sample>.AD, .DP and .GQ
//
// snpEff runs once per VCF; the BSA-seq table is read back from its annotated
// VCF. opts.BSAseq is ignored. The returned paths are in that order per input.
func CreateSuperVcfWithInputs(variants []string, opts SnpEffOptions, inputs *SuperVcfInputs) ([]string, error) {
	if inputs == nil {
		return nil, fmt.Errorf("annotation inputs must not be nil")
	}
	fmt.Println("Variants: ", variants)

	if inputs.GeneDesc == nil {
		fmt.Print("No --gene-description-tsv given: skipping gene descriptions (Description column will be NA)\n\n")
	} else {
		fmt.Printf("Using %d preloaded gene descriptions\n-------------------------------------------------\n\n", len(inputs.GeneDesc))
	}

	if inputs.PrgMap == nil {
		fmt.Print("No --prg given: skipping PRG hits (PRG columns will be NA)\n\n")
	} else {
		fmt.Printf("Using %d preloaded PRG entries\n-------------------------------------------------\n\n", len(inputs.PrgMap))
	}

	// =============================================== Run SnpEff =================================================== //
	fmt.Println("Running SnpEff ...")
	opts.BSAseq = false // the plain table comes from the snpEff pass; the BSA-seq one is derived below
	runs, err := runSnpEffDetailed(variants, inputs.DB, inputs.SnpEffDir, inputs.ConfigPath, opts)
	if err != nil {
		fmt.Printf("SnpEff failed with error: %s\n...", err)
		return nil, err
	}

	//============================================== Adding Desc and PRGs =========================================== //
	type table struct {
		path   string
		reused bool // the split table was reused, so an up-to-date super VCF can be too
	}
	var prgTsvFiles []string
	for _, run := range runs {
		bsaTsv, bsaReused, err := writeBsaseqTable(run)
		if err != nil {
			return nil, err
		}
		for _, tbl := range []table{{run.SplitTsv, run.Reused}, {bsaTsv, run.Reused && bsaReused}} {
			outputFileName := superVcfOutputName(tbl.path)
			marker := outputFileName + ".done"
			fp := superVcfFingerprint(tbl.path, inputs.DescPath, inputs.PrgPath)
			if tbl.reused && markerMatches(marker, fp, outputFileName) {
				fmt.Printf("Super VCF is up to date, reusing: %s\n", outputFileName)
				prgTsvFiles = append(prgTsvFiles, outputFileName)
				continue
			}
			_ = os.Remove(marker)

			outputFileName, err := annotateSuperVcfFile(tbl.path, inputs.GeneDesc, inputs.PrgMap)
			if err != nil {
				return nil, err
			}
			if err := writeMarkerAtomic(marker, fp); err != nil {
				fmt.Printf("Warning: could not record Super VCF reuse marker %s: %v\n", marker, err)
			}
			prgTsvFiles = append(prgTsvFiles, outputFileName)
			fmt.Printf("\nCreated: %s\n", outputFileName)
		}
	}

	return prgTsvFiles, nil
}

// CreateSuperVcf runs snpEff on the variants and adds PRG hits (when
// prgBlastFile is non-empty) and gene descriptions (when desc is non-empty).
// When either optional file is omitted, its columns are still written (so the
// table layout never changes) using default placeholder values.
// Both the plain and the BSA-seq table are written (see CreateSuperVcfWithInputs).
func CreateSuperVcf(variants []string, db string, desc string, prgBlastFile string) (error, []string) {
	inputs, err := PrepareSuperVcfInputs(db, desc, prgBlastFile)
	if err != nil {
		return err, nil
	}
	out, err := CreateSuperVcfWithInputs(variants, SnpEffOptions{}, inputs)
	if err != nil {
		return err, []string{}
	}
	return nil, out
}

// superVcfOutputName maps <stem>.snpEff_EFF.tsv to
// <stem>.snpEff_EFF_SUPER_VCF.tsv (warehouse.SuffixSuperTsv).
func superVcfOutputName(snpEffTsvFile string) string {
	return strings.TrimSuffix(strings.TrimSuffix(snpEffTsvFile, ".tsv"), ".txt") + "_SUPER_VCF.tsv"
}

// bsaseqInfix marks the BSA-seq variant of an annotation table: the same rows
// as the plain table plus per-sample AD, DP and GQ columns. It goes before the
// snpEff suffix so both variants keep the warehouse suffixes and live side by
// side: <stem>.snpEff_EFF_SUPER_VCF.tsv and <stem>.bsaseq.snpEff_EFF_SUPER_VCF.tsv.
const bsaseqInfix = ".bsaseq"

// bsaseqTablePath maps <stem>.snpEff_EFF.tsv to <stem>.bsaseq.snpEff_EFF.tsv.
func bsaseqTablePath(splitTsv string) string {
	return strings.TrimSuffix(splitTsv, ".snpEff_EFF.tsv") + bsaseqInfix + ".snpEff_EFF.tsv"
}

// bsaseqTableFingerprint identifies the inputs of one BSA-seq split table: the
// annotated VCF it is read from.
func bsaseqTableFingerprint(snpEffVcfGz string) string {
	h := sha256.New()
	fmt.Fprintf(h, "schema\t%s\nbsaseq\n", annotationTableSchema)
	fingerprintFile(h, "snpeffvcf", snpEffVcfGz)
	return hex.EncodeToString(h.Sum(nil))
}

// writeBsaseqTable writes the BSA-seq split table for one snpEff run by
// re-reading its annotated VCF, so snpEff itself runs once for both tables.
// It reports whether an up-to-date table was reused.
func writeBsaseqTable(run snpEffRun) (string, bool, error) {
	out := bsaseqTablePath(run.SplitTsv)
	marker := out + ".done"
	fp := bsaseqTableFingerprint(run.VcfGz)
	if markerMatches(marker, fp, out) {
		fmt.Printf("BSA-seq table is up to date, reusing: %s\n", out)
		return out, true, nil
	}
	_ = os.Remove(marker)

	fmt.Printf("Writing BSA-seq table (with AD, DP, GQ): %s\n", out)
	if err := utils.VariantsToTableFile(run.VcfGz, out, utils.VariantsToTableOptions{
		BSAseq:          true,
		ShowBar:         true,
		AnnExpand:       appendSplitAnnotation,
		AnnExpandHeader: snpEffAnnHeaders,
	}); err != nil {
		return "", false, fmt.Errorf("writing BSA-seq table %s: %w", out, err)
	}
	if err := writeMarkerAtomic(marker, fp); err != nil {
		fmt.Printf("Warning: could not record BSA-seq table reuse marker %s: %v\n", marker, err)
	}
	return out, false, nil
}

func annotateSuperVcfFile(snpEffTsvFile string, geneDesc map[string]string, prgMap map[string]prgEntry) (string, error) {
	outputFileName := superVcfOutputName(snpEffTsvFile)
	if err := streamEnrichTsv(snpEffTsvFile, outputFileName, enrichSpec{
		includePrg:  true,
		prgMap:      prgMap,
		includeDesc: true,
		descHeader:  "Description",
		geneDesc:    geneDesc,
	}); err != nil {
		return "", err
	}
	return outputFileName, nil
}
