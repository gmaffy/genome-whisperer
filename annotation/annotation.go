package annotation

import (
	"bufio"
	"bytes"
	"crypto/sha256"
	"encoding/hex"
	"fmt"
	"io"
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

func RunSnpEff(vcfs []string, db string, bsaseq bool) (error, []string, []string) {
	snpEffDir, configPath, err := snpEffPaths()
	if err != nil {
		return err, []string{}, []string{}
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
		return dbErr, []string{}, []string{}
	}
	fmt.Printf("DATABASE FOUND: %s\n", db)

	return runSnpEffWithConfig(vcfs, db, snpEffDir, configPath, bsaseq)
}

func buildSnpEffArgs(configPath, statsHtml, db, vcf string) []string {
	return []string{
		"-c", configPath,
		"-stats", statsHtml,
		"-noLog",
		"-o", "gatk",
		db,
		vcf,
	}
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
const annotationTableSchema = "snpeff-eff-table/v3"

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

func snpEffRunFingerprint(vcf, snpEffDir, configPath, db string, bsaseq bool) (string, error) {
	if _, err := os.Stat(vcf); err != nil {
		return "", err
	}
	h := sha256.New()
	fmt.Fprintf(h, "schema\t%s\n", annotationTableSchema)
	fingerprintFile(h, "vcf", vcf)
	fmt.Fprintf(h, "db\t%s\t%t\n", db, bsaseq)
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

func canReuseSnpEffOutputs(snpEffVcfGz, splitTsv, doneMarker, wantFP string) bool {
	return markerMatches(doneMarker, wantFP, snpEffVcfGz, splitTsv)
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
// single Go pass that writes both the bgzipped annotated VCF (snpEffVcfGz)
// and the EFF-split table (splitTsv). No uncompressed VCF or raw-EFF table is
// ever written to disk.
func streamSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv, statsHtml string, bsaseq bool) error {
	args := buildSnpEffArgs(configPath, statsHtml, db, vcf)
	fmt.Printf("snpEff %s (streaming -> %s + %s)\n", strings.Join(args, " "), snpEffVcfGz, splitTsv)

	cmd := exec.Command("snpEff", args...)
	cmd.Env = snpEffEnvWithDefaultHeap(os.Environ(), 4)

	stdout, err := cmd.StdoutPipe()
	if err != nil {
		return fmt.Errorf("creating snpEff stdout pipe: %w", err)
	}
	var stderrBuf bytes.Buffer
	cmd.Stderr = &stderrBuf

	if err := cmd.Start(); err != nil {
		return fmt.Errorf("starting snpEff: %w", err)
	}

	commit, abort, streamErr := utils.StreamVCFToBGZFAndTable(
		stdout,
		snpEffVcfGz,
		splitTsv,
		utils.VariantsToTableOptions{
			BSAseq:          bsaseq,
			ShowBar:         true,
			EFFExpand:       appendSplitEFF,
			EFFExpandHeader: snpEffSplitHeaders,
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

	return commit(true, false)
}

// snpEffRun describes the per-input result of runSnpEffWithConfig.
type snpEffRun struct {
	SplitTsv string // <stem>.snpEff_EFF.tsv
	VcfGz    string // <stem>.snpEff.vcf.gz
	Reused   bool   // outputs were up to date and snpEff did not run
}

func runSnpEffWithConfig(vcfs []string, db, snpEffDir, configPath string, bsaseq bool) (error, []string, []string) {
	runs, err := runSnpEffDetailed(vcfs, db, snpEffDir, configPath, bsaseq)
	if err != nil {
		return err, []string{}, []string{}
	}
	tsvFiles := make([]string, 0, len(runs))
	vcfFiles := make([]string, 0, len(runs))
	for _, r := range runs {
		tsvFiles = append(tsvFiles, r.SplitTsv)
		vcfFiles = append(vcfFiles, r.VcfGz)
	}
	return nil, tsvFiles, vcfFiles
}

func runSnpEffDetailed(vcfs []string, db, snpEffDir, configPath string, bsaseq bool) ([]snpEffRun, error) {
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

		fp, fpErr := snpEffRunFingerprint(vcf, snpEffDir, configPath, db, bsaseq)
		if fpErr == nil && canReuseSnpEffOutputs(snpEffVcfGz, splitTsv, doneMarker, fp) {
			fmt.Printf("SnpEff outputs are up to date, reusing: %s and %s\n", snpEffVcfGz, splitTsv)
			runs = append(runs, snpEffRun{SplitTsv: splitTsv, VcfGz: snpEffVcfGz, Reused: true})
			continue
		}
		_ = os.Remove(doneMarker)

		if err := streamSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv, statsHtml, bsaseq); err != nil {
			return nil, err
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
	ExonRank          string
	Errors            string
	Warnings          string
}

// snpEffSplitHeaders names the columns that replace the raw EFF column in
// <stem>.snpEff_EFF.tsv, in the order appendSplitEFF writes them.
var snpEffSplitHeaders = []string{
	"SNPEFF_EFFECT", "SNPEff_IMPACT", "SNPEFF_FUNCTIONAL_CLASS",
	"SNPEFF_CODON_CHANGE", "SNPEFF_AMINO_ACID_CHANGE", "SNPEFF_GENE_NAME",
	"SNPEFF_TRANSCRIPT_BIOTYPE", "SNPEFF_GENE_CODING",
	"SNPEFF_TRANSCRIPT_ID", "SNPEFF_EXON_RANK", "ERRORS", "WARNINGS",
}

// effFixedFields is the number of '|' fields snpEff always writes inside the
// parentheses in GATK mode (Impact .. Exon_Rank).
const effFixedFields = 9

// effParts holds one parsed GATK-mode EFF value. All slices alias the input.
type effParts struct {
	missing bool
	// fixed[0] is the effect name; fixed[1..9] are Impact, Functional_Class,
	// Codon_Change, Amino_Acid_Change, Gene_Name, Transcript_BioType,
	// Gene_Coding, Transcript_ID and Exon_Rank.
	fixed [1 + effFixedFields][]byte
	// errWarn is the optional trailing field: errors and warnings joined by '+'.
	errWarn []byte
}

// isMissingEFF reports whether eff means "no annotation" (empty, "." or "NA").
func isMissingEFF(eff []byte) bool {
	eff = bytes.TrimSpace(eff)
	return len(eff) == 0 || bytes.Equal(eff, []byte(".")) || bytes.Equal(eff, []byte("NA"))
}

// parseEFF splits one EFF value as written by `snpEff -o gatk`, which uses
// EFF format version 2 and keeps a single (highest-impact) effect:
//
//	Effect(Impact|Functional_Class|Codon_Change|Amino_Acid_Change|Gene_Name|
//	       Transcript_BioType|Gene_Coding|Transcript_ID|Exon_Rank[|Errors+Warnings])
//
// snpEff appends the last field only when non-empty, joining errors and then
// warnings with '+'. If several comma-separated effects are present, only the
// first is read. Fields are trimmed; absent fields are empty. No allocation.
func parseEFF(eff []byte) (p effParts) {
	if isMissingEFF(eff) {
		p.missing = true
		return p
	}
	if comma := bytes.IndexByte(eff, ','); comma >= 0 {
		eff = eff[:comma]
	}
	open := bytes.IndexByte(eff, '(')
	if open < 0 {
		p.fixed[0] = bytes.TrimSpace(eff)
		return p
	}
	p.fixed[0] = bytes.TrimSpace(eff[:open])
	inner := eff[open+1:]
	if end := bytes.LastIndexByte(inner, ')'); end >= 0 {
		inner = inner[:end]
	}
	for i := 1; i <= effFixedFields; i++ {
		bar := bytes.IndexByte(inner, '|')
		if bar < 0 {
			p.fixed[i] = bytes.TrimSpace(inner)
			return p
		}
		p.fixed[i] = bytes.TrimSpace(inner[:bar])
		inner = inner[bar+1:]
	}
	p.errWarn = bytes.TrimSpace(inner)
	return p
}

// appendErrWarn appends the '+'-separated codes in ew whose kind matches
// wantErrors (codes starting with "ERROR") to dst, joined by '+'.
func appendErrWarn(dst, ew []byte, wantErrors bool) []byte {
	first := true
	for len(ew) > 0 {
		tok := ew
		if plus := bytes.IndexByte(ew, '+'); plus >= 0 {
			tok, ew = ew[:plus], ew[plus+1:]
		} else {
			ew = nil
		}
		tok = bytes.TrimSpace(tok)
		if len(tok) == 0 || bytes.HasPrefix(tok, []byte("ERROR")) != wantErrors {
			continue
		}
		if !first {
			dst = append(dst, '+')
		}
		dst = append(dst, tok...)
		first = false
	}
	return dst
}

// appendSplitEFF appends the len(snpEffSplitHeaders) tab-separated columns for
// eff to dst. A missing EFF becomes "NA" in every column. It is the
// utils.VariantsToTableOptions.EFFExpand hook used when streaming snpEff output.
func appendSplitEFF(dst, eff []byte) []byte {
	p := parseEFF(eff)
	if p.missing {
		for i := range snpEffSplitHeaders {
			if i > 0 {
				dst = append(dst, '\t')
			}
			dst = append(dst, "NA"...)
		}
		return dst
	}
	for i, v := range p.fixed {
		if i > 0 {
			dst = append(dst, '\t')
		}
		dst = append(dst, v...)
	}
	dst = append(dst, '\t')
	dst = appendErrWarn(dst, p.errWarn, true)
	dst = append(dst, '\t')
	dst = appendErrWarn(dst, p.errWarn, false)
	return dst
}

func parseEffColumn(effColValue string) SnpEffEffect {
	cols := strings.Split(string(appendSplitEFF(nil, []byte(effColValue))), "\t")
	return SnpEffEffect{
		Effect:            cols[0],
		Impact:            cols[1],
		FunctionalClass:   cols[2],
		CodonChange:       cols[3],
		AminoAcidChange:   cols[4],
		GeneName:          cols[5],
		TranscriptBiotype: cols[6],
		GeneCoding:        cols[7],
		TranscriptID:      cols[8],
		ExonRank:          cols[9],
		Errors:            cols[10],
		Warnings:          cols[11],
	}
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

		if err := utils.VariantsToTableFile(variantFile, variantTsvFile, utils.VariantsToTableOptions{
			BSAseq:  bsaseq,
			EFFMode: utils.EFFAlways,
			ShowBar: true,
		}); err != nil {
			return "", err
		}

		sErr, splitFile := splitEffColumns(variantTsvFile)
		_ = os.Remove(variantTsvFile)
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

		if err := utils.VariantsToTableFile(variantFile, variantTsvFile, utils.VariantsToTableOptions{
			BSAseq:  bsaseq,
			EFFMode: utils.EFFAlways,
			ShowBar: true,
		}); err != nil {
			return "", err
		}

		sErr, splitFile := splitEffColumns(variantTsvFile)
		_ = os.Remove(variantTsvFile)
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
func CreateSuperVcfWithInputs(variants []string, bsaseq bool, inputs *SuperVcfInputs) ([]string, error) {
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
		fmt.Print("No --prg given: skipping PRG hits (PRG columns will be 0)\n\n")
	} else {
		fmt.Printf("Using %d preloaded PRG entries\n-------------------------------------------------\n\n", len(inputs.PrgMap))
	}

	// =============================================== Run SnpEff =================================================== //
	fmt.Println("Running SnpEff ...")
	runs, err := runSnpEffDetailed(variants, inputs.DB, inputs.SnpEffDir, inputs.ConfigPath, bsaseq)
	if err != nil {
		fmt.Printf("SnpEff failed with error: %s\n...", err)
		return nil, err
	}

	//============================================== Adding Desc and PRGs =========================================== //
	var prgTsvFiles []string
	for _, run := range runs {
		outputFileName := superVcfOutputName(run.SplitTsv)
		marker := outputFileName + ".done"
		fp := superVcfFingerprint(run.SplitTsv, inputs.DescPath, inputs.PrgPath)
		if run.Reused && markerMatches(marker, fp, outputFileName) {
			fmt.Printf("Super VCF is up to date, reusing: %s\n", outputFileName)
			prgTsvFiles = append(prgTsvFiles, outputFileName)
			continue
		}
		_ = os.Remove(marker)

		outputFileName, err := annotateSuperVcfFile(run.SplitTsv, inputs.GeneDesc, inputs.PrgMap)
		if err != nil {
			return nil, err
		}
		if err := writeMarkerAtomic(marker, fp); err != nil {
			fmt.Printf("Warning: could not record Super VCF reuse marker %s: %v\n", marker, err)
		}
		prgTsvFiles = append(prgTsvFiles, outputFileName)
		fmt.Printf("\nCreated: %s\n", outputFileName)
	}

	return prgTsvFiles, nil
}

// CreateSuperVcf runs snpEff on the variants and adds PRG hits (when
// prgBlastFile is non-empty) and gene descriptions (when desc is non-empty).
// When either optional file is omitted, its columns are still written (so the
// table layout never changes) using default placeholder values.
func CreateSuperVcf(variants []string, db string, bsaseq bool, desc string, prgBlastFile string) (error, []string) {
	inputs, err := PrepareSuperVcfInputs(db, desc, prgBlastFile)
	if err != nil {
		return err, nil
	}
	out, err := CreateSuperVcfWithInputs(variants, bsaseq, inputs)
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

func annotateSuperVcfFile(snpEffTsvFile string, geneDesc map[string]string, prgMap map[string]prgEntry) (string, error) {
	outputFileName := superVcfOutputName(snpEffTsvFile)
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

	tmpOutput := outputFileName + ".tmp"
	_ = os.Remove(tmpOutput)

	out, err := os.Create(tmpOutput)
	if err != nil {
		return "", err
	}
	closed := false
	defer func() {
		if !closed {
			out.Close()
			_ = os.Remove(tmpOutput)
		}
	}()

	writer := bufio.NewWriterSize(out, 1<<20)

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
		_ = os.Remove(tmpOutput)
		return "", fmt.Errorf("closing %s: %w", outputFileName, err)
	}
	if err := os.Rename(tmpOutput, outputFileName); err != nil {
		_ = os.Remove(tmpOutput)
		return "", fmt.Errorf("renaming %s to %s: %w", tmpOutput, outputFileName, err)
	}

	return outputFileName, nil
}
