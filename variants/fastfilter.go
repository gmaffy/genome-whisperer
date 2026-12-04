package variants

import (
	"bufio"
	"bytes"
	"compress/flate"
	"compress/gzip"
	"fmt"
	"io"
	"math"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"sync"

	"github.com/biogo/hts/bgzf"
	"github.com/fatih/color"
	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/schollz/progressbar/v3"
)

// DefaultHardFilterConfig returns the standard GATK best-practice SNP and INDEL
// hard-filter thresholds.
func DefaultHardFilterConfig() utils.HardFilterConfig {
	return utils.HardFilterConfig{
		SNP_QD_Min:               2.0,
		SNP_QUAL_Min:             30.0,
		SNP_SOR_Max:              3.0,
		SNP_FS_Max:               60.0,
		SNP_MQ_Min:               40.0,
		SNP_MQRankSum_Min:        -12.5,
		SNP_ReadPosRankSum_Min:   -8.0,
		INDEL_QD_Min:             2.0,
		INDEL_QUAL_Min:           30.0,
		INDEL_FS_Max:             200.0,
		INDEL_ReadPosRankSum_Min: -20.0,
		INDEL_SOR_Max:            10.0,
	}
}

// FilterVcf hard filters a joint VCF using a parallel streaming parser and
// returns the path of the filtered file (<input>.hard_filtered.vcf.gz, indexed
// with a single-pass .tbi). Rejected records are written alongside to
// <input>.lowqual.vcf.gz. An existing filtered VCF that is still up to date is
// reused rather than rebuilt — see staleFilteredVcf.
//
// The threshold profile follows the caller, because the two produce different
// annotations:
//
//   - gatk:        FILTER=PASS/., QUAL, QualByDepth, FisherStrand,
//     StrandOddsRatio, MQ and the rank-sum tests, per GATK VariantFiltration
//     semantics (missing/./NaN annotations pass; --light-filtering keeps
//     QUAL/QD/MQ/FS/SOR and drops only MQRankSum and ReadPosRankSum).
//   - deepvariant: FILTER=PASS/., QUAL and genotype quality (at least one
//     sample with GQ >= minGQ). DeepVariant emits none of the GATK annotations,
//     so applying the GATK profile to its output would silently filter on QUAL
//     alone.
func FilterVcf(opts Options, vcf string) (string, error) {
	prefix, err := trimVCFSuffix(vcf)
	if err != nil {
		return "", err
	}
	return FilterVcfTo(opts, vcf, prefix+".hard_filtered.vcf.gz")
}

// FilterVcfTo filters vcf to an explicit output path outVcf (ending in .vcf.gz
// for parallel BGZF + .tbi/.csi indexing, or .vcf for uncompressed output, e.g.
// giant-chromosome GATK BaseRecalibrator runs where .tbi cannot address >2^29 bp).
// Rejected records are always written alongside the input to <prefix>.lowqual.vcf.gz.
func FilterVcfTo(opts Options, vcf, outVcf string) (string, error) {
	prefix, err := trimVCFSuffix(vcf)
	if err != nil {
		return "", err
	}
	if !strings.HasSuffix(outVcf, ".vcf.gz") && !strings.HasSuffix(outVcf, ".vcf") {
		return "", fmt.Errorf("output VCF %q does not end with .vcf or .vcf.gz", outVcf)
	}
	filteredVcf := outVcf
	rejectedVcf := prefix + ".lowqual.vcf.gz"
	plainOut := strings.HasSuffix(filteredVcf, ".vcf")

	cfg := opts.HardFilter
	minGQ := opts.MinGQ
	if minGQ <= 0 {
		minGQ = 20
	}

	profile := "GATK best practices"
	if cfg.LightFilter {
		profile = "GATK light (rank-sums dropped)"
	}
	profileKey := "gatk"
	isDeepVariant := strings.ToLower(opts.Caller) == "deepvariant"
	if isDeepVariant {
		profile = fmt.Sprintf("DeepVariant (QUAL + GQ >= %d)", minGQ)
		profileKey = "deepvariant"
	}

	stamp := filterStamp(cfg, profileKey, minGQ)
	inStamp := filterInputStamp(vcf)

	// ------------------------ reuse a valid, up-to-date filtered VCF ------------------------ //

	if _, sErr := os.Stat(filteredVcf); sErr == nil {
		why := staleFilteredVcf(opts, vcf, filteredVcf, stamp)
		if why == "" {
			color.Green("Filtered VCF is up to date, reusing: %s\n\n", filteredVcf)
			return filteredVcf, nil
		}
		color.Yellow("Existing filtered VCF %s, re-filtering: %s\n\n", why, filteredVcf)
		cleanupVcfTemp(filteredVcf)
		os.Remove(rejectedVcf)
	}

	color.Cyan("Hard filtering %s using %s\n\n", vcf, profile)

	br, closeIn, err := openVCFStream(vcf)
	if err != nil {
		return "", fmt.Errorf("open %q: %w", vcf, err)
	}
	defer closeIn()

	hdr, err := parseVCFHeader(br)
	if err != nil {
		return "", fmt.Errorf("VCF header %q: %w", vcf, err)
	}

	fp := detectFilterProfile(hdr)
	reportActiveFilters(fp, cfg, isDeepVariant, minGQ)

	f := &fastFilterer{
		hdr:           hdr,
		cfg:           cfg,
		isDeepVariant: isDeepVariant,
		minGQ:         minGQ,
		stamp:         stamp,
		inputStamp:    inStamp,
		plainOut:      plainOut,
	}
	if err := f.run(br, filteredVcf, rejectedVcf); err != nil {
		return "", err
	}
	return filteredVcf, nil
}

func trimVCFSuffix(vcf string) (string, error) {
	switch {
	case strings.HasSuffix(vcf, ".vcf.gz"):
		return strings.TrimSuffix(vcf, ".vcf.gz"), nil
	case strings.HasSuffix(vcf, ".vcf"):
		return strings.TrimSuffix(vcf, ".vcf"), nil
	default:
		return "", fmt.Errorf("vcf file %q does not end with .vcf or .vcf.gz", vcf)
	}
}

// ── header & provenance stamp ─────────────────────────────────────────────────

// filterStampKey names the header line FilterVcf writes into every VCF it
// produces, recording the thresholds that produced it.
const (
	filterStampKey      = "GenomeWhispererHardFilter"
	filterInputStampKey = "GenomeWhispererHardFilterInput"
)

// filterInputStamp captures the input VCF's byte size and modification time so
// staleFilteredVcf notices when an upstream merge rebuilt .all.vcf.gz (e.g.
// adding a missing chromosome or repairing a gVCF) without changing sample names.
func filterInputStamp(vcf string) string {
	info, err := os.Stat(vcf)
	if err != nil {
		return ""
	}
	return fmt.Sprintf("size=%d,mtime=%d", info.Size(), info.ModTime().UnixNano())
}

// filterStamp renders a threshold set as one VCF header value. Nothing else in
// a filtered VCF says how it was filtered, so this is what lets a later run
// tell an output it can reuse from one built to different thresholds. Writing
// the values out rather than a hash of them means the header doubles as
// provenance for anyone reading the VCF by hand.
func filterStamp(cfg utils.HardFilterConfig, profile string, minGQ int) string {
	num := func(v float64) string { return strconv.FormatFloat(v, 'g', -1, 64) }

	return strings.Join([]string{
		"profile=" + profile,
		"light=" + strconv.FormatBool(cfg.LightFilter),
		"snpQD=" + num(cfg.SNP_QD_Min),
		"snpQUAL=" + num(cfg.SNP_QUAL_Min),
		"snpSOR=" + num(cfg.SNP_SOR_Max),
		"snpFS=" + num(cfg.SNP_FS_Max),
		"snpMQ=" + num(cfg.SNP_MQ_Min),
		"snpMQRankSum=" + num(cfg.SNP_MQRankSum_Min),
		"snpReadPosRankSum=" + num(cfg.SNP_ReadPosRankSum_Min),
		"indelQD=" + num(cfg.INDEL_QD_Min),
		"indelQUAL=" + num(cfg.INDEL_QUAL_Min),
		"indelFS=" + num(cfg.INDEL_FS_Max),
		"indelReadPosRankSum=" + num(cfg.INDEL_ReadPosRankSum_Min),
		"indelSOR=" + num(cfg.INDEL_SOR_Max),
		"minGQ=" + strconv.Itoa(minGQ),
	}, ",")
}

// staleFilteredVcf reports why the filtered VCF beside a joint VCF cannot be
// reused, or "" when it can. Freshness is judged from content, never from
// timestamps, because MergeGvcfs may rewrite the joint VCF on every run.
func staleFilteredVcf(opts Options, vcf, filteredVcf, stamp string) string {
	// --skip-verification skips the integrity check only, as in mergeOneGroup.
	if !opts.SkipVerification {
		if vErr := utils.ValidateGvcf(filteredVcf, opts.Verbose, opts.Quick); vErr != nil {
			return fmt.Sprintf("is corrupt (%v)", vErr)
		}
	}

	// The remaining checks run even under --skip-verification: they are header
	// reads, and skipping them means a changed threshold or a re-merged cohort
	// silently keeps the previous run's variants.
	had, hErr := vcfHeaderValue(filteredVcf, filterStampKey)
	switch {
	case hErr != nil:
		return fmt.Sprintf("has an unreadable header (%v)", hErr)
	case had == "":
		return "records no filter settings"
	case had != stamp:
		return fmt.Sprintf("was filtered with different settings (%s)", had)
	}

	want, wErr := vcfSampleNames(vcf)
	if wErr != nil {
		return fmt.Sprintf("cannot be checked against %s (%v)", filepath.Base(vcf), wErr)
	}
	have, sErr := vcfSampleNames(filteredVcf)
	if sErr != nil {
		return fmt.Sprintf("has no readable sample columns (%v)", sErr)
	}
	if !sampleNamesMatch(want, have) {
		return fmt.Sprintf("holds %d samples, %s now holds %d", len(have), filepath.Base(vcf), len(want))
	}

	if wantIn := filterInputStamp(vcf); wantIn != "" {
		hadIn, inErr := vcfHeaderValue(filteredVcf, filterInputStampKey)
		if inErr != nil {
			return fmt.Sprintf("has an unreadable input stamp (%v)", inErr)
		}
		if hadIn != "" && hadIn != wantIn {
			return fmt.Sprintf("was built from a previous version of %s (%s vs %s)", filepath.Base(vcf), hadIn, wantIn)
		}
	}

	return ""
}

// vcfHeaderValue returns the value of the first ##<key>=<value> line in a VCF
// header, or "" when the header has none. It stops at #CHROM, so it never
// touches the records.
func vcfHeaderValue(vcf, key string) (string, error) {
	in, cleanup, err := openVCFHeader(vcf)
	if err != nil {
		return "", fmt.Errorf("open %q: %w", vcf, err)
	}
	defer cleanup()

	prefix := "##" + key + "="

	scanner := bufio.NewScanner(in)
	// Header lines get long with many samples.
	scanner.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)

	for scanner.Scan() {
		line := scanner.Text()
		if strings.HasPrefix(line, prefix) {
			return strings.TrimPrefix(line, prefix), nil
		}
		if !strings.HasPrefix(line, "##") {
			break
		}
	}
	if err := scanner.Err(); err != nil {
		return "", fmt.Errorf("scanning %s: %w", vcf, err)
	}
	return "", nil
}

// openVCF opens a .vcf, .vcf.gz (bgzip or plain gzip) for streaming reads.
// BGZF files are decompressed across a bounded worker pool.
func openVCF(path string) (io.Reader, func(), error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, nil, err
	}
	peek := make([]byte, 18)
	n, _ := io.ReadFull(f, peek)
	if _, err := f.Seek(0, io.SeekStart); err != nil {
		f.Close()
		return nil, nil, err
	}
	peek = peek[:n]

	isGzip := n >= 2 && peek[0] == 0x1f && peek[1] == 0x8b
	isBGZF := isGzip && n >= 16 && peek[3]&4 != 0 && peek[12] == 'B' && peek[13] == 'C'

	switch {
	case isBGZF:
		threads := max(1, runtime.GOMAXPROCS(0)/4)
		if threads > 4 {
			threads = 4
		}
		bz, err := bgzf.NewReader(f, threads)
		if err != nil {
			f.Close()
			return nil, nil, fmt.Errorf("open bgzf: %w", err)
		}
		return bz, func() { bz.Close(); f.Close() }, nil
	case isGzip:
		gz, err := gzip.NewReader(f)
		if err != nil {
			f.Close()
			return nil, nil, fmt.Errorf("open gzip: %w", err)
		}
		return gz, func() { gz.Close(); f.Close() }, nil
	default:
		return f, func() { f.Close() }, nil
	}
}

func openVCFStream(path string) (*bufio.Reader, func(), error) {
	r, closer, err := openVCF(path)
	if err != nil {
		return nil, nil, err
	}
	return bufio.NewReaderSize(r, 4<<20), closer, nil
}

// ── VCF header parsing & caller detection ─────────────────────────────────────

type fieldDef struct {
	Number string
	Type   string
}

type vcfHeader struct {
	Meta      []string // "##…" lines, without trailing newline
	ChromLine string   // "#CHROM\t..." line verbatim, without trailing newline
	Samples   []string
	Infos     map[string]fieldDef
	Formats   map[string]fieldDef
}

func parseVCFHeader(br *bufio.Reader) (*vcfHeader, error) {
	h := &vcfHeader{Infos: map[string]fieldDef{}, Formats: map[string]fieldDef{}}
	for {
		line, err := br.ReadString('\n')
		line = strings.TrimRight(line, "\r\n")
		switch {
		case strings.HasPrefix(line, "##"):
			h.Meta = append(h.Meta, line)
			if strings.HasPrefix(line, "##INFO=<") {
				if id, def, ok := parseFieldDef(line[len("##INFO=<"):]); ok {
					h.Infos[id] = def
				}
			} else if strings.HasPrefix(line, "##FORMAT=<") {
				if id, def, ok := parseFieldDef(line[len("##FORMAT=<"):]); ok {
					h.Formats[id] = def
				}
			}
		case strings.HasPrefix(line, "#CHROM"):
			h.ChromLine = line
			cols := strings.Split(line, "\t")
			if len(cols) > 9 {
				h.Samples = cols[9:]
			}
			return h, nil
		case line != "":
			return nil, fmt.Errorf("VCF header has no #CHROM line before the first record")
		}
		if err != nil {
			if err == io.EOF {
				return nil, fmt.Errorf("VCF ended before the #CHROM header line")
			}
			return nil, err
		}
	}
}

// parseFieldDef extracts ID, Number and Type from ##INFO=<…> / ##FORMAT=<…>.
// Respects quoted descriptions including escaped quotes (\").
func parseFieldDef(body string) (string, fieldDef, bool) {
	var id string
	var def fieldDef
	inQuote := false
	start := 0
	take := func(kv string) {
		eq := strings.IndexByte(kv, '=')
		if eq < 0 {
			return
		}
		switch kv[:eq] {
		case "ID":
			id = kv[eq+1:]
		case "Number":
			def.Number = kv[eq+1:]
		case "Type":
			def.Type = kv[eq+1:]
		}
	}
	for i := 0; i < len(body); i++ {
		switch body[i] {
		case '\\':
			if inQuote && i+1 < len(body) {
				i++ // skip escaped character inside quoted description
			}
		case '"':
			inQuote = !inQuote
		case ',', '>':
			if !inQuote {
				take(body[start:i])
				start = i + 1
			}
		}
	}
	return id, def, id != ""
}

type filterProfile struct {
	Caller            string
	HasQD             bool
	HasFS             bool
	HasSOR            bool
	HasMQ             bool
	HasMQRankSum      bool
	HasReadPosRankSum bool
	HasGQ             bool
}

func (p filterProfile) hasGATKAnnotations() bool { return p.HasQD || p.HasFS || p.HasSOR || p.HasMQ }

func detectFilterProfile(h *vcfHeader) filterProfile {
	p := filterProfile{Caller: "unknown"}
	if h == nil {
		return p
	}
	_, p.HasQD = h.Infos["QD"]
	_, p.HasFS = h.Infos["FS"]
	_, p.HasSOR = h.Infos["SOR"]
	_, p.HasMQ = h.Infos["MQ"]
	_, p.HasMQRankSum = h.Infos["MQRankSum"]
	_, p.HasReadPosRankSum = h.Infos["ReadPosRankSum"]
	_, p.HasGQ = h.Formats["GQ"]

	var meta strings.Builder
	for _, l := range h.Meta {
		if strings.HasPrefix(l, "##contig") || strings.HasPrefix(l, "##INFO") || strings.HasPrefix(l, "##FORMAT") {
			continue
		}
		meta.WriteString(strings.ToLower(l))
	}
	m := meta.String()
	switch {
	case strings.Contains(m, "deepvariant"):
		p.Caller = "deepvariant"
	case strings.Contains(m, "haplotypecaller") || strings.Contains(m, "gatk"):
		p.Caller = "gatk"
	case p.hasGATKAnnotations():
		p.Caller = "gatk-like"
	case p.HasGQ:
		p.Caller = "deepvariant-like"
	}
	return p
}

func reportActiveFilters(p filterProfile, cfg utils.HardFilterConfig, isDeepVariant bool, minGQ int) {
	if isDeepVariant {
		color.Blue("Detected header caller: %s | active profile: DeepVariant (FILTER=PASS/., QUAL, ALT-carrier GQ >= %d)", p.Caller, minGQ)
		if !p.HasGQ {
			color.Yellow("DeepVariant profile selected but FORMAT/GQ is not declared in the header; filtering on FILTER and QUAL.")
		}
		return
	}
	mode := "GATK best-practice (strict)"
	if cfg.LightFilter {
		mode = "GATK light (rank-sums dropped)"
	}
	color.Blue("Detected header caller: %s | active profile: %s", p.Caller, mode)
	active := []string{"FILTER=PASS/.", "QUAL"}
	add := func(present bool, name string) {
		if present {
			active = append(active, name)
		}
	}
	add(p.HasQD, "QD")
	add(p.HasMQ, "MQ")
	add(p.HasFS, "FS")
	add(p.HasSOR, "SOR")
	if !cfg.LightFilter {
		add(p.HasMQRankSum, "MQRankSum")
		add(p.HasReadPosRankSum, "ReadPosRankSum")
	}
	color.Blue("Active annotation filters: %s", strings.Join(active, ", "))
	if !p.hasGATKAnnotations() {
		color.Yellow("No GATK INFO annotations found in header; relying on FILTER and QUAL (use --caller deepvariant for GQ filtering).")
	}
}

// ── byte-level record parsing & classification ────────────────────────────────

type dropReason int

const (
	dropNone dropReason = iota
	dropMalformed
	dropFilterField
	dropQUAL
	dropQD
	dropMQ
	dropFS
	dropSOR
	dropMQRankSum
	dropReadPosRankSum
	dropDeepVariantGQ
	nDropReasons
)

var dropReasonNames = [nDropReasons]string{
	dropMalformed:      "malformed record",
	dropFilterField:    "FILTER not PASS/.",
	dropQUAL:           "QUAL below minimum",
	dropQD:             "QD below minimum",
	dropMQ:             "MQ below minimum",
	dropFS:             "FS above maximum",
	dropSOR:            "SOR above maximum",
	dropMQRankSum:      "MQRankSum below minimum",
	dropReadPosRankSum: "ReadPosRankSum below minimum",
	dropDeepVariantGQ:  "DeepVariant: no ALT-carrying sample reached min-GQ",
}

// dropReasonFilterTags maps each drop reason to the VCF FILTER tag stamped onto
// rejected records in .lowqual.vcf.gz (empty means preserve the input FILTER).
var dropReasonFilterTags = [nDropReasons]string{
	dropQUAL:           "LowQUAL",
	dropQD:             "LowQD",
	dropMQ:             "LowMQ",
	dropFS:             "HighFS",
	dropSOR:            "HighSOR",
	dropMQRankSum:      "LowMQRankSum",
	dropReadPosRankSum: "LowReadPosRankSum",
	dropDeepVariantGQ:  "LowGQ",
}

var lowqualFilterHeaderLines = []string{
	`##FILTER=<ID=LowQUAL,Description="QUAL below minimum threshold">`,
	`##FILTER=<ID=LowQD,Description="QD below minimum threshold">`,
	`##FILTER=<ID=LowMQ,Description="MQ below minimum threshold">`,
	`##FILTER=<ID=HighFS,Description="FS above maximum threshold">`,
	`##FILTER=<ID=HighSOR,Description="SOR above maximum threshold">`,
	`##FILTER=<ID=LowMQRankSum,Description="MQRankSum below minimum threshold">`,
	`##FILTER=<ID=LowReadPosRankSum,Description="ReadPosRankSum below minimum threshold">`,
	`##FILTER=<ID=LowGQ,Description="No variant-carrying sample reached minimum GQ">`,
}

type siteInfo struct {
	qd, fs, sor, mq, mqrs, rprs                   float64
	hasQD, hasFS, hasSOR, hasMQ, hasMQRS, hasRPRS bool
}

func parseFloatField(b []byte) (float64, bool) {
	if len(b) == 0 || (len(b) == 1 && b[0] == '.') {
		return 0, false
	}
	v, err := strconv.ParseFloat(string(b), 64)
	if err != nil || math.IsNaN(v) {
		return 0, false
	}
	return v, true
}

func parseSiteInfo(info []byte) siteInfo {
	var si siteInfo
	if len(info) == 1 && info[0] == '.' {
		return si
	}
	for len(info) > 0 {
		j := bytes.IndexByte(info, ';')
		kv := info
		if j >= 0 {
			kv, info = info[:j], info[j+1:]
		} else {
			info = nil
		}
		e := bytes.IndexByte(kv, '=')
		if e < 0 {
			continue
		}
		v := kv[e+1:]
		switch string(kv[:e]) {
		case "QD":
			si.qd, si.hasQD = parseFloatField(v)
		case "FS":
			si.fs, si.hasFS = parseFloatField(v)
		case "SOR":
			si.sor, si.hasSOR = parseFloatField(v)
		case "MQ":
			si.mq, si.hasMQ = parseFloatField(v)
		case "MQRankSum":
			si.mqrs, si.hasMQRS = parseFloatField(v)
		case "ReadPosRankSum":
			si.rprs, si.hasRPRS = parseFloatField(v)
		}
	}
	return si
}

// isNonVariantAlt reports ALT entries that carry no variant call on their own
// (missing "." or gVCF "<NON_REF>").
func isNonVariantAlt(a []byte) bool {
	return len(a) == 0 || (len(a) == 1 && a[0] == '.') || bytes.Equal(a, []byte("<NON_REF>"))
}

// isSymbolicOrStar reports symbolic alleles (<DEL>, <DUP>, …) and spanning
// deletions (*), which should not force a SNP/MNP record to be misclassified as
// an indel or vice versa.
func isSymbolicOrStar(a []byte) bool {
	return (len(a) == 1 && a[0] == '*') || (len(a) > 0 && a[0] == '<')
}

// classifyAlts classifies a record's REF and ALT slices into SNP, INDEL, or MNP.
// Records whose only ALTs are symbolic SVs (<DEL>, etc.) return (false, false, false).
// Spanning deletions (*) and <NON_REF> are ignored when determining variant class.
func classifyAlts(ref []byte, alts [][]byte) (isSNP, isIndel, isMNP bool) {
	refLen := len(ref)
	if refLen == 0 || len(alts) == 0 {
		return false, false, false
	}
	hasSequenceAlt := false
	sameLen := true
	for _, a := range alts {
		if isNonVariantAlt(a) || isSymbolicOrStar(a) {
			continue
		}
		hasSequenceAlt = true
		if len(a) != refLen {
			sameLen = false
		}
	}
	if !hasSequenceAlt {
		return false, false, false
	}
	if !sameLen {
		return false, true, false
	}
	if refLen == 1 {
		return true, false, false
	}
	return false, false, true
}

// evalGATK evaluates a single record against the GATK hard-filter profile.
// Missing/./NaN annotations pass (GATK VariantFiltration semantics).
// LightFilter keeps QUAL/QD/MQ/FS/SOR and drops only MQRankSum and ReadPosRankSum.
// Structural variants (unclassified symbolic alleles) are kept.
func evalGATK(filterCol []byte, qual float64, hasQual bool, si *siteInfo, isSNP, isIndel, isMNP bool, cfg utils.HardFilterConfig) dropReason {
	if len(filterCol) > 0 && !bytes.Equal(filterCol, []byte("PASS")) && !bytes.Equal(filterCol, []byte(".")) {
		return dropFilterField
	}
	strict := !cfg.LightFilter
	switch {
	case isSNP:
		if hasQual && qual < cfg.SNP_QUAL_Min {
			return dropQUAL
		}
		if si.hasQD && si.qd < cfg.SNP_QD_Min {
			return dropQD
		}
		if si.hasMQ && si.mq < cfg.SNP_MQ_Min {
			return dropMQ
		}
		if si.hasFS && si.fs > cfg.SNP_FS_Max {
			return dropFS
		}
		if si.hasSOR && si.sor > cfg.SNP_SOR_Max {
			return dropSOR
		}
		if strict && si.hasMQRS && si.mqrs < cfg.SNP_MQRankSum_Min {
			return dropMQRankSum
		}
		if strict && si.hasRPRS && si.rprs < cfg.SNP_ReadPosRankSum_Min {
			return dropReadPosRankSum
		}
		return dropNone

	case isIndel, isMNP:
		if hasQual && qual < cfg.INDEL_QUAL_Min {
			return dropQUAL
		}
		if si.hasQD && si.qd < cfg.INDEL_QD_Min {
			return dropQD
		}
		if si.hasFS && si.fs > cfg.INDEL_FS_Max {
			return dropFS
		}
		if si.hasSOR && si.sor > cfg.INDEL_SOR_Max {
			return dropSOR
		}
		if strict && si.hasRPRS && si.rprs < cfg.INDEL_ReadPosRankSum_Min {
			return dropReadPosRankSum
		}
		return dropNone

	default:
		// Structural variants or other symbolic alleles: keep (provided FILTER passed).
		return dropNone
	}
}

// evalDeepVariant evaluates a record against the DeepVariant profile:
// FILTER must be PASS/./empty, QUAL >= qualMin, and (when samples and FORMAT/GQ
// are present) at least one ALT-carrying sample must have GQ >= minGQ.
func evalDeepVariant(filterCol []byte, qual float64, hasQual bool, isSNP, isIndel, isMNP bool, formatCol, samplesRest []byte, cfg utils.HardFilterConfig, minGQ int) dropReason {
	return evalDeepVariantWithAlts(filterCol, qual, hasQual, isSNP, isIndel, isMNP, nil, formatCol, samplesRest, cfg, minGQ)
}

func evalDeepVariantWithAlts(filterCol []byte, qual float64, hasQual bool, isSNP, isIndel, isMNP bool, alts [][]byte, formatCol, samplesRest []byte, cfg utils.HardFilterConfig, minGQ int) dropReason {
	if len(filterCol) > 0 && !bytes.Equal(filterCol, []byte("PASS")) && !bytes.Equal(filterCol, []byte(".")) {
		return dropFilterField
	}
	if !isSNP && !isIndel && !isMNP {
		return dropNone
	}
	qualMin := cfg.SNP_QUAL_Min
	if isIndel || isMNP {
		qualMin = cfg.INDEL_QUAL_Min
	}
	if hasQual && qual < qualMin {
		return dropQUAL
	}
	// Sites-only VCFs (no sample columns): QUAL is all there is.
	if len(samplesRest) == 0 || len(formatCol) == 0 {
		return dropNone
	}
	gqIdx := findFormatKeyIndex(formatCol, "GQ")
	if gqIdx < 0 {
		// No GQ subfield on this record: no sample can reach minGQ.
		return dropDeepVariantGQ
	}
	gtIdx := findFormatKeyIndex(formatCol, "GT")
	if gtIdx < 0 {
		if anySampleGQAtLeast(samplesRest, gqIdx, minGQ) {
			return dropNone
		}
		return dropDeepVariantGQ
	}
	if anyAltCarrierGQAtLeast(samplesRest, gtIdx, gqIdx, minGQ, alts) {
		return dropNone
	}
	return dropDeepVariantGQ
}

// findFormatKeyIndex returns the 0-based colon index of key in FORMAT, or -1.
func findFormatKeyIndex(format []byte, key string) int {
	for idx := 0; ; idx++ {
		j := bytes.IndexByte(format, ':')
		tok := format
		if j >= 0 {
			tok = format[:j]
		}
		if string(tok) == key {
			return idx
		}
		if j < 0 {
			return -1
		}
		format = format[j+1:]
	}
}

// extractSubfield returns the idx-th colon-delimited subfield of col, or nil.
func extractSubfield(col []byte, idx int) []byte {
	cur := col
	for k := 0; k < idx; k++ {
		c := bytes.IndexByte(cur, ':')
		if c < 0 {
			return nil
		}
		cur = cur[c+1:]
	}
	if len(cur) == 0 {
		return nil
	}
	if c := bytes.IndexByte(cur, ':'); c >= 0 {
		cur = cur[:c]
	}
	return cur
}

// gtCarriesVariantAlt reports whether a VCF GT subfield (e.g. "0/1", "1|2", "1")
// carries at least one non-reference variant allele (ignoring ".", "0",
// "<NON_REF>", and spanning deletions "*" when alts is supplied).
func gtCarriesVariantAlt(gt []byte, alts [][]byte) bool {
	for len(gt) > 0 {
		sep := -1
		for i, b := range gt {
			if b == '/' || b == '|' {
				sep = i
				break
			}
		}
		tok := gt
		if sep >= 0 {
			tok = gt[:sep]
			gt = gt[sep+1:]
		} else {
			gt = nil
		}
		if len(tok) == 0 || (len(tok) == 1 && (tok[0] == '.' || tok[0] == '0')) {
			continue
		}
		idx := 0
		valid := true
		for _, ch := range tok {
			if ch < '0' || ch > '9' {
				valid = false
				break
			}
			idx = idx*10 + int(ch-'0')
		}
		if !valid || idx < 1 {
			continue
		}
		if len(alts) == 0 {
			return true
		}
		if idx-1 < len(alts) {
			a := alts[idx-1]
			if !isNonVariantAlt(a) && !(len(a) == 1 && a[0] == '*') {
				return true
			}
		}
	}
	return false
}

// anyAltCarrierGQAtLeast scans tab-separated sample columns and returns true as
// soon as any sample carrying a variant ALT allele has FORMAT/GQ >= minGQ.
func anyAltCarrierGQAtLeast(samples []byte, gtIdx, gqIdx, minGQ int, alts [][]byte) bool {
	for len(samples) > 0 {
		tab := bytes.IndexByte(samples, '\t')
		col := samples
		if tab >= 0 {
			col = samples[:tab]
			samples = samples[tab+1:]
		} else {
			samples = nil
		}
		gt := extractSubfield(col, gtIdx)
		if len(gt) == 0 || !gtCarriesVariantAlt(gt, alts) {
			continue
		}
		gq := extractSubfield(col, gqIdx)
		if len(gq) == 0 {
			continue
		}
		if v, ok := parseGQInt(gq); ok && v >= minGQ {
			return true
		}
	}
	return false
}

// anySampleGQAtLeast scans tab-separated sample columns and returns true as
// soon as any sample has FORMAT/GQ >= minGQ (fallback when FORMAT has no GT).
func anySampleGQAtLeast(samples []byte, gqIdx, minGQ int) bool {
	for len(samples) > 0 {
		tab := bytes.IndexByte(samples, '\t')
		col := samples
		if tab >= 0 {
			col = samples[:tab]
			samples = samples[tab+1:]
		} else {
			samples = nil
		}
		cur := extractSubfield(col, gqIdx)
		if len(cur) == 0 {
			continue
		}
		if v, ok := parseGQInt(cur); ok && v >= minGQ {
			return true
		}
	}
	return false
}

func parseGQInt(b []byte) (int, bool) {
	if len(b) == 0 || (len(b) == 1 && b[0] == '.') {
		return 0, false
	}
	// Fast integer path.
	n := 0
	allDigits := true
	for _, ch := range b {
		if ch < '0' || ch > '9' {
			allDigits = false
			break
		}
		n = n*10 + int(ch-'0')
	}
	if allDigits {
		return n, true
	}
	// Float GQ fallback (some callers write e.g. "20.0").
	if f, ok := parseFloatField(b); ok {
		return int(f), true
	}
	return 0, false
}

// splitFixedCols splits up to the first 8 fixed VCF columns (CHROM..INFO) plus
// optional FORMAT (col 8), returning the remaining sample columns (nil if
// sites-only) and ok=false if fewer than 8 fixed columns exist.
func splitFixedCols(line []byte, cols [][]byte) (hasFormat bool, samples []byte, ok bool) {
	rest := line
	for i := 0; i < 8; i++ {
		j := bytes.IndexByte(rest, '\t')
		if j < 0 {
			if i == 7 {
				cols[7] = rest
				cols[8] = nil
				return false, nil, true
			}
			return false, nil, false
		}
		cols[i] = rest[:j]
		rest = rest[j+1:]
	}
	// Column 8 (FORMAT) is present.
	j := bytes.IndexByte(rest, '\t')
	if j < 0 {
		cols[8] = rest
		return true, nil, true
	}
	cols[8] = rest[:j]
	return true, rest[j+1:], true
}

// ── parallel streaming pipeline ───────────────────────────────────────────────

type fastFilterer struct {
	hdr           *vcfHeader
	cfg           utils.HardFilterConfig
	isDeepVariant bool
	minGQ         int
	stamp         string
	inputStamp    string
	plainOut      bool
}

type lineBatch struct {
	seq    int
	arena  []byte
	starts []int
}

const (
	filterBatchMaxLines = 8192
	filterBatchMaxBytes = 8 << 20
)

type indexEntry struct {
	chrom      string
	beg, end   int
	begV, endV vpos
}

type passRec struct {
	chrom    string
	beg, end int
	n        int
}

type batchResult struct {
	seq     int
	pass    []byte
	recs    []passRec
	rej     []byte
	read    int
	written int
	drops   [nDropReasons]int
	nLines  int
}

type workerState struct {
	cols   [][]byte
	alts   [][]byte
	chroms map[string]string
}

func newWorkerState() *workerState {
	return &workerState{cols: make([][]byte, 9), chroms: map[string]string{}}
}

func (ws *workerState) internChrom(b []byte) string {
	if s, ok := ws.chroms[string(b)]; ok {
		return s
	}
	s := string(b)
	if len(ws.chroms) < 1<<16 {
		ws.chroms[s] = s
	}
	return s
}

func (f *fastFilterer) processLine(line []byte, ws *workerState, res *batchResult) {
	cols := ws.cols
	hasFmt, samples, ok := splitFixedCols(line, cols)
	var pos int64
	if ok {
		pos, _ = strconv.ParseInt(string(cols[1]), 10, 64)
	}
	if !ok || pos < 1 || len(cols[3]) == 0 {
		res.read++
		res.drops[dropMalformed]++
		res.rej = append(append(res.rej, line...), '\n')
		return
	}

	// Skip non-variant sites (e.g. ALT == "." or "<NON_REF>" only).
	ws.alts = ws.alts[:0]
	altField := cols[4]
	for {
		j := bytes.IndexByte(altField, ',')
		a := altField
		if j >= 0 {
			a = altField[:j]
		}
		ws.alts = append(ws.alts, a)
		if j < 0 {
			break
		}
		altField = altField[j+1:]
	}
	hasVariantAlt := false
	for _, a := range ws.alts {
		if !isNonVariantAlt(a) {
			hasVariantAlt = true
			break
		}
	}
	if !hasVariantAlt {
		return
	}

	res.read++
	isSNP, isIndel, isMNP := classifyAlts(cols[3], ws.alts)
	qual, hasQual := parseFloatField(cols[5])

	var why dropReason
	if f.isDeepVariant {
		var fmtCol []byte
		if hasFmt {
			fmtCol = cols[8]
		}
		why = evalDeepVariantWithAlts(cols[6], qual, hasQual, isSNP, isIndel, isMNP, ws.alts, fmtCol, samples, f.cfg, f.minGQ)
	} else {
		si := parseSiteInfo(cols[7])
		why = evalGATK(cols[6], qual, hasQual, &si, isSNP, isIndel, isMNP, f.cfg)
	}

	if why != dropNone {
		res.drops[why]++
		res.rej = appendRejectedRecord(res.rej, line, cols, why)
		return
	}

	chrom := ws.internChrom(cols[0])
	start := len(res.pass)
	res.pass = append(append(res.pass, line...), '\n')
	res.recs = append(res.recs, passRec{
		chrom: chrom,
		beg:   int(pos) - 1,
		end:   int(pos) - 1 + len(cols[3]),
		n:     len(res.pass) - start,
	})
	res.written++
}

func readLineInto(br *bufio.Reader, arena []byte) ([]byte, int, error) {
	start := len(arena)
	for {
		chunk, err := br.ReadSlice('\n')
		arena = append(arena, chunk...)
		if err == bufio.ErrBufferFull {
			continue
		}
		if n := len(arena); n > start && arena[n-1] == '\n' {
			arena = arena[:n-1]
			if n := len(arena); n > start && arena[n-1] == '\r' {
				arena = arena[:n-1]
			}
		}
		return arena, start, err
	}
}

// appendRejectedRecord writes line to dst, stamping the failure tag into the
// FILTER column (cols[6]) when why carries one.
func appendRejectedRecord(dst, line []byte, cols [][]byte, why dropReason) []byte {
	tag := dropReasonFilterTags[why]
	if tag == "" {
		return append(append(dst, line...), '\n')
	}
	filterStart := len(cols[0]) + len(cols[1]) + len(cols[2]) + len(cols[3]) + len(cols[4]) + len(cols[5]) + 6
	filterEnd := filterStart + len(cols[6])
	dst = append(dst, line[:filterStart]...)
	cur := cols[6]
	if len(cur) == 0 || bytes.Equal(cur, []byte("PASS")) || bytes.Equal(cur, []byte(".")) {
		dst = append(dst, tag...)
	} else {
		dst = append(dst, cur...)
		dst = append(dst, ';')
		dst = append(dst, tag...)
	}
	dst = append(dst, line[filterEnd:]...)
	return append(dst, '\n')
}

func writeStampedHeader(w io.Writer, h *vcfHeader, stamp, inputStamp string, extraMeta []string) error {
	var b bytes.Buffer
	stampPrefix := "##" + filterStampKey + "="
	inStampPrefix := "##" + filterInputStampKey + "="
	existing := make(map[string]bool, len(extraMeta))
	for _, l := range h.Meta {
		if strings.HasPrefix(l, stampPrefix) || strings.HasPrefix(l, inStampPrefix) {
			continue
		}
		existing[l] = true
		b.WriteString(l)
		b.WriteByte('\n')
	}
	for _, extra := range extraMeta {
		if !existing[extra] {
			b.WriteString(extra)
			b.WriteByte('\n')
		}
	}
	if stamp != "" {
		b.WriteString(stampPrefix)
		b.WriteString(stamp)
		b.WriteByte('\n')
	}
	if inputStamp != "" {
		b.WriteString(inStampPrefix)
		b.WriteString(inputStamp)
		b.WriteByte('\n')
	}
	b.WriteString(h.ChromLine)
	b.WriteByte('\n')
	_, err := w.Write(b.Bytes())
	return err
}

func filterWorkerBudgets(procs int) (filterWorkers, passCompressWorkers, rejCompressWorkers int) {
	if procs < 1 {
		procs = 1
	}
	filterWorkers = max(1, procs/2)
	passCompressWorkers = max(1, procs/2)
	rejCompressWorkers = max(1, procs/4)
	return filterWorkers, passCompressWorkers, rejCompressWorkers
}

func (f *fastFilterer) run(br *bufio.Reader, filteredVcf, rejectedVcf string) error {
	tmpFiltered := tempGvcfPath(filteredVcf)
	tmpRejected := tempGvcfPath(rejectedVcf)
	cleanupVcfTemp(tmpFiltered)
	cleanupVcfTemp(tmpRejected)

	cleanupBoth := func() {
		cleanupVcfTemp(tmpFiltered)
		cleanupVcfTemp(tmpRejected)
	}

	hfFile, err := os.Create(tmpFiltered)
	if err != nil {
		return fmt.Errorf("create %q: %w", tmpFiltered, err)
	}
	badFile, err := os.Create(tmpRejected)
	if err != nil {
		hfFile.Close()
		cleanupBoth()
		return fmt.Errorf("create %q: %w", tmpRejected, err)
	}

	workers, passWorkers, rejWorkers := filterWorkerBudgets(runtime.GOMAXPROCS(0))

	hfOut := bufio.NewWriterSize(hfFile, 1<<20)
	badOut := bufio.NewWriterSize(badFile, 1<<20)
	var hfW *bgzfWriter
	var passWriter io.Writer
	if f.plainOut {
		passWriter = hfOut
	} else {
		hfW = newBGZFWriterPool(hfOut, flate.DefaultCompression, passWorkers)
		passWriter = hfW
	}
	// Rejected records are written with BestSpeed (level 1) and a smaller worker
	// pool so CPU goes to the passing output rather than compressing discarded noise.
	badW := newBGZFWriterPool(badOut, flate.BestSpeed, rejWorkers)

	closeAll := func() error {
		var e1 error
		if hfW != nil {
			e1 = hfW.Close()
		}
		e2 := badW.Close()
		e3 := hfOut.Flush()
		e4 := badOut.Flush()
		e5 := hfFile.Close()
		e6 := badFile.Close()
		for _, e := range []error{e1, e2, e3, e4, e5, e6} {
			if e != nil {
				return e
			}
		}
		return nil
	}

	if err := writeStampedHeader(passWriter, f.hdr, f.stamp, f.inputStamp, nil); err != nil {
		_ = closeAll()
		cleanupBoth()
		return err
	}
	if err := writeStampedHeader(badW, f.hdr, f.stamp, f.inputStamp, lowqualFilterHeaderLines); err != nil {
		_ = closeAll()
		cleanupBoth()
		return err
	}

	batches := make(chan *lineBatch, workers*2)
	results := make(chan *batchResult, workers*2)
	arenas := sync.Pool{New: func() any { return make([]byte, 0, filterBatchMaxBytes+(1<<16)) }}

	var readErr error
	go func() {
		defer close(batches)
		seq := 0
		for {
			b := &lineBatch{seq: seq, arena: arenas.Get().([]byte)[:0], starts: make([]int, 0, filterBatchMaxLines+1)}
			var err error
			for len(b.starts) < filterBatchMaxLines && len(b.arena) < filterBatchMaxBytes {
				var start int
				b.arena, start, err = readLineInto(br, b.arena)
				if len(b.arena) > start && b.arena[start] != '#' {
					b.starts = append(b.starts, start)
				} else {
					b.arena = b.arena[:start]
				}
				if err != nil {
					break
				}
			}
			if len(b.starts) > 0 {
				b.starts = append(b.starts, len(b.arena))
				batches <- b
				seq++
			}
			if err != nil {
				if err != io.EOF {
					readErr = err
				}
				return
			}
		}
	}()

	var wg sync.WaitGroup
	for range workers {
		wg.Add(1)
		go func() {
			defer wg.Done()
			ws := newWorkerState()
			for b := range batches {
				res := &batchResult{seq: b.seq, nLines: len(b.starts) - 1}
				for i := 0; i+1 < len(b.starts); i++ {
					f.processLine(b.arena[b.starts[i]:b.starts[i+1]], ws, res)
				}
				arenas.Put(b.arena[:0])
				results <- res
			}
		}()
	}
	go func() { wg.Wait(); close(results) }()

	bar := progressbar.Default(-1, "Filtering variants")
	var (
		entries []indexEntry
		needCSI bool
		read    int
		written int
		drops   [nDropReasons]int
		pending = map[int]*batchResult{}
		next    = 0
	)
	emit := func(res *batchResult) {
		read += res.read
		written += res.written
		for i, n := range res.drops {
			drops[i] += n
		}
		if f.plainOut {
			if len(res.pass) > 0 {
				_, _ = hfOut.Write(res.pass)
			}
		} else {
			off := 0
			for _, r := range res.recs {
				rec := res.pass[off : off+r.n]
				off += r.n
				if !needCSI && r.end > tbiMaxPos {
					// Coordinates past 2^29 bp (~536.8 Mb, e.g. onion) cannot
					// be addressed by .tbi. Drop buffered index entries
					// immediately so memory stays O(1) on giant genomes, and
					// fall back to a .csi index after writing finishes.
					needCSI = true
					entries = nil
				}
				if needCSI {
					hfW.Write(rec)
				} else {
					hfW.Reserve(len(rec))
					beg := hfW.Pos()
					hfW.Write(rec)
					entries = append(entries, indexEntry{chrom: r.chrom, beg: r.beg, end: r.end, begV: beg, endV: hfW.Pos()})
				}
			}
		}
		if len(res.rej) > 0 {
			badW.Write(res.rej)
		}
		_ = bar.Add(res.nLines)
	}
	for res := range results {
		pending[res.seq] = res
		for {
			r, ok := pending[next]
			if !ok {
				break
			}
			delete(pending, next)
			emit(r)
			next++
		}
	}
	_ = bar.Finish()
	fmt.Println()

	closeErr := closeAll()
	if readErr != nil {
		cleanupBoth()
		return fmt.Errorf("reading variants: %w", readErr)
	}
	if closeErr != nil {
		cleanupBoth()
		return fmt.Errorf("writing filtered VCF: %w", closeErr)
	}

	if !f.plainOut {
		if needCSI {
			color.Yellow("Positions exceed 2^29 bp TBI limit; writing .csi index via tabix -C ...\n")
			if out, err := exec.Command("tabix", "-f", "-C", "-p", "vcf", tmpFiltered).CombinedOutput(); err != nil {
				os.Remove(tmpFiltered + ".csi")
				color.Yellow("CSI index not written: %v (%s)\n", err, strings.TrimSpace(string(out)))
			}
		} else if err := writeTabix(tmpFiltered+".tbi", hfW, entries); err != nil {
			os.Remove(tmpFiltered + ".tbi")
			color.Yellow("Tabix index not written: %v\n", err)
		}
	}

	// Remove any stale companion indexes on the final destination (e.g. a .tbi
	// from an earlier run before a >536.8 Mb chromosome switched it to .csi)
	// before atomically renaming the new files into place.
	for _, ext := range []string{".tbi", ".csi", ".idx"} {
		_ = os.Remove(filteredVcf + ext)
	}
	if err := commitVcfOutput(tmpRejected, rejectedVcf); err != nil {
		cleanupBoth()
		return err
	}
	if err := commitVcfOutput(tmpFiltered, filteredVcf); err != nil {
		cleanupBoth()
		return err
	}

	color.Green("Kept %d of %d variants -> %s (rejected %d -> %s)\n", written, read, filteredVcf, read-written, rejectedVcf)
	for i, n := range drops {
		if n > 0 {
			color.Blue("  %10d  %s", n, dropReasonNames[i])
		}
	}
	fmt.Println()
	return nil
}
