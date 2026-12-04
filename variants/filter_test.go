package variants

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/biogo/hts/bgzf"
	"github.com/biogo/hts/bgzf/index"
	"github.com/biogo/hts/tabix"
	"github.com/gmaffy/genome-whisperer/utils"
)

// gatkDefaults mirrors the flag defaults on VariantCalling.
func gatkDefaults() utils.HardFilterConfig {
	return utils.HardFilterConfig{
		SNP_QD_Min: 2.0, SNP_QUAL_Min: 30.0, SNP_SOR_Max: 3.0, SNP_FS_Max: 60.0,
		SNP_MQ_Min: 40.0, SNP_MQRankSum_Min: -12.5, SNP_ReadPosRankSum_Min: -8.0,
		INDEL_QD_Min: 2.0, INDEL_QUAL_Min: 30.0, INDEL_FS_Max: 200.0,
		INDEL_ReadPosRankSum_Min: -20.0, INDEL_SOR_Max: 10.0,
	}
}

const goodInfo = "QD=20;FS=1.0;SOR=0.5;MQ=60;MQRankSum=0.0;ReadPosRankSum=0.0"

// readVCFRecords reads all non-header data lines from a plain or gzip/BGZF VCF.
func readVCFRecords(t *testing.T, path string) []string {
	t.Helper()
	in, cleanup, err := openVCF(path)
	if err != nil {
		t.Fatalf("open %s: %v", path, err)
	}
	defer cleanup()

	var lines []string
	sc := bufio.NewScanner(in)
	sc.Buffer(make([]byte, 0, 64*1024), 10*1024*1024)
	for sc.Scan() {
		line := sc.Text()
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		lines = append(lines, line)
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("scan %s: %v", path, err)
	}
	return lines
}

// ---------------------------------------------------------------------------
// classifyAlts
// ---------------------------------------------------------------------------

func TestClassifyAlts(t *testing.T) {
	cases := []struct {
		name              string
		ref               string
		alts              []string
		snp, indel, mnp   bool
	}{
		{"SNP", "A", []string{"G"}, true, false, false},
		{"deletion", "AT", []string{"A"}, false, true, false},
		{"insertion", "A", []string{"ATG"}, false, true, false},
		{"MNP", "AT", []string{"GC"}, false, false, true},
		{"SNP with spanning deletion *", "A", []string{"G", "*"}, true, false, false},
		{"indel with spanning deletion *", "AT", []string{"A", "*"}, false, true, false},
		{"symbolic SV", "A", []string{"<DEL>"}, false, false, false},
	}

	for _, c := range cases {
		var altBytes [][]byte
		for _, a := range c.alts {
			altBytes = append(altBytes, []byte(a))
		}
		snp, indel, mnp := classifyAlts([]byte(c.ref), altBytes)
		if snp != c.snp || indel != c.indel || mnp != c.mnp {
			t.Errorf("%s: got snp=%v indel=%v mnp=%v, want %v/%v/%v", c.name, snp, indel, mnp, c.snp, c.indel, c.mnp)
		}
	}
}

// ---------------------------------------------------------------------------
// GATK profile (strict + light + FILTER + missing/NaN)
// ---------------------------------------------------------------------------

func TestFastFilterGATKProfile(t *testing.T) {
	cfg := gatkDefaults()

	cases := []struct {
		name   string
		ref    string
		alt    string
		qual   string
		filter string
		info   string
		light  bool
		want   bool
	}{
		{"all annotations good", "A", "G", "500", "PASS", goodInfo, false, true},
		{"FILTER dot passes", "A", "G", "500", ".", goodInfo, false, true},
		{"FILTER LowQual fails", "A", "G", "500", "LowQual", goodInfo, false, false},
		{"FILTER RefCall fails", "A", "G", "500", "RefCall", goodInfo, false, false},
		{"QUAL below minimum", "A", "G", "10", "PASS", goodInfo, false, false},
		{"missing QUAL dot passes", "A", "G", ".", "PASS", goodInfo, false, true},
		{"QD below minimum", "A", "G", "500", "PASS", "QD=1.0;FS=1.0;SOR=0.5;MQ=60", false, false},
		{"FS above maximum", "A", "G", "500", "PASS", "QD=20;FS=99;SOR=0.5;MQ=60", false, false},
		{"SOR above maximum", "A", "G", "500", "PASS", "QD=20;FS=1.0;SOR=9.9;MQ=60", false, false},
		{"MQ below minimum", "A", "G", "500", "PASS", "QD=20;FS=1.0;SOR=0.5;MQ=10", false, false},
		{"MQRankSum below minimum (strict)", "A", "G", "500", "PASS", "QD=20;FS=1.0;SOR=0.5;MQ=60;MQRankSum=-20.0", false, false},
		{"ReadPosRankSum below minimum (strict)", "A", "G", "500", "PASS", "QD=20;FS=1.0;SOR=0.5;MQ=60;ReadPosRankSum=-30.0", false, false},
		// Light mode: drops rank-sums, keeps QUAL/QD/MQ/FS/SOR (fixing legacy zero-FS/SOR bug).
		{"MQRankSum ignored in light mode", "A", "G", "500", "PASS", "QD=20;FS=1.0;SOR=0.5;MQ=60;MQRankSum=-20.0", true, true},
		{"ReadPosRankSum ignored in light mode", "A", "G", "500", "PASS", "QD=20;FS=1.0;SOR=0.5;MQ=60;ReadPosRankSum=-30.0", true, true},
		{"normal FS/SOR kept in light mode", "A", "G", "500", "PASS", goodInfo, true, true},
		{"high FS still fails in light mode", "A", "G", "500", "PASS", "QD=20;FS=61.0;SOR=0.5;MQ=60", true, false},
		// GATK VariantFiltration semantics: missing / "." / NaN annotations pass.
		{"no annotations at all", "A", "G", "500", ".", ".", false, true},
		{"dot and NaN annotations pass", "A", "G", "500", ".", "QD=.;FS=NaN;MQ=nan", false, true},
		// Indel thresholds.
		{"indel FS 100 passes", "AT", "A", "500", "PASS", "QD=20;FS=100;SOR=5;ReadPosRankSum=-10", false, true},
		{"indel FS 201 fails", "AT", "A", "500", "PASS", "QD=20;FS=201;SOR=5", false, false},
		{"indel SOR 11 fails", "AT", "A", "500", "PASS", "QD=20;FS=10;SOR=11", false, false},
		{"indel ignores MQ", "AT", "A", "500", "PASS", "QD=20;FS=10;SOR=1;MQ=5", false, true},
		{"indel ReadPosRankSum -25 fails strict", "AT", "A", "500", "PASS", "QD=20;FS=10;SOR=1;ReadPosRankSum=-25", false, false},
		{"indel ReadPosRankSum -25 passes light", "AT", "A", "500", "PASS", "QD=20;FS=10;SOR=1;ReadPosRankSum=-25", true, true},
		// Structural variants kept when FILTER passes.
		{"symbolic SV kept", "A", "<DEL>", "10", "PASS", ".", false, true},
	}

	for _, c := range cases {
		t.Run(c.name, func(t *testing.T) {
			cCfg := cfg
			cCfg.LightFilter = c.light
			si := parseSiteInfo([]byte(c.info))
			qual, hasQual := parseFloatField([]byte(c.qual))
			snp, indel, mnp := classifyAlts([]byte(c.ref), [][]byte{[]byte(c.alt)})
			got := evalGATK([]byte(c.filter), qual, hasQual, &si, snp, indel, mnp, cCfg) == dropNone
			if got != c.want {
				t.Errorf("%s: passed=%v, want %v", c.name, got, c.want)
			}
		})
	}
}

func TestZeroHardFilterConfigDiscardsAlmostEverything(t *testing.T) {
	si := parseSiteInfo([]byte(goodInfo))
	if evalGATK([]byte("PASS"), 500, true, &si, true, false, false, utils.HardFilterConfig{}) == dropNone {
		t.Error("a zero config should reject a variant with SOR>0 and FS>0")
	}
	if evalGATK([]byte("PASS"), 500, true, &si, true, false, false, gatkDefaults()) != dropNone {
		t.Error("the same variant must pass with real defaults")
	}
}

// ---------------------------------------------------------------------------
// DeepVariant profile
// ---------------------------------------------------------------------------

func TestFastFilterDeepVariantProfile(t *testing.T) {
	cfg := gatkDefaults()

	cases := []struct {
		name   string
		record string
		minGQ  int
		want   bool
	}{
		{
			name:   "QUAL ok and one sample confident",
			record: "A01\t100\t.\tA\tG\t500\tPASS\t.\tGT:GQ\t0/1:60\t0/0:5",
			minGQ:  20, want: true,
		},
		{
			name:   "second sample confident (short-circuit)",
			record: "A01\t100\t.\tA\tG\t500\tPASS\t.\tGT:DP:GQ\t0/1:30:5\t0/1:40:25",
			minGQ:  20, want: true,
		},
		{
			name:   "FILTER RefCall fails even with high QUAL and GQ",
			record: "A01\t100\t.\tA\tG\t500\tRefCall\t.\tGT:GQ\t0/1:60\t0/1:60",
			minGQ:  20, want: false,
		},
		{
			name:   "QUAL below minimum",
			record: "A01\t100\t.\tA\tG\t5\tPASS\t.\tGT:GQ\t0/1:60\t0/1:60",
			minGQ:  20, want: false,
		},
		{
			name:   "no sample reaches minGQ",
			record: "A01\t100\t.\tA\tG\t500\tPASS\t.\tGT:GQ\t0/1:5\t0/0:9",
			minGQ:  20, want: false,
		},
		{
			name:   "hom-ref high GQ does not rescue low-GQ ALT carrier",
			record: "A01\t100\t.\tA\tG\t500\tPASS\t.\tGT:GQ\t0/1:5\t0/0:99",
			minGQ:  20, want: false,
		},
		{
			name:   "phased hom-alt and multiallelic ALT carriers pass when GQ >= minGQ",
			record: "A01\t100\t.\tA\tG,T\t500\tPASS\t.\tGT:GQ\t0/0:99\t0|2:25",
			minGQ:  20, want: true,
		},
		{
			name:   "exactly at minGQ is kept",
			record: "A01\t100\t.\tA\tG\t500\t.\t.\tGT:GQ\t0/1:20\t0/0:1",
			minGQ:  20, want: true,
		},
		{
			name:   "indel uses indel QUAL threshold",
			record: "A01\t100\t.\tAT\tA\t20\tPASS\t.\tGT:GQ\t0/1:60\t0/0:60",
			minGQ:  20, want: false,
		},
		{
			name:   "sites-only record above QUAL kept",
			record: "A01\t100\t.\tA\tG\t500\tPASS\t.",
			minGQ:  20, want: true,
		},
		{
			name:   "sites-only record below QUAL dropped",
			record: "A01\t100\t.\tA\tG\t5\tPASS\t.",
			minGQ:  20, want: false,
		},
	}

	cols := make([][]byte, 9)
	for _, c := range cases {
		t.Run(c.name, func(t *testing.T) {
			hasFmt, samples, ok := splitFixedCols([]byte(c.record), cols)
			if !ok {
				t.Fatalf("bad test record: %s", c.record)
			}
			var fmtCol []byte
			if hasFmt {
				fmtCol = cols[8]
			}
			qual, hasQual := parseFloatField(cols[5])
			snp, indel, mnp := classifyAlts(cols[3], [][]byte{cols[4]})
			got := evalDeepVariant(cols[6], qual, hasQual, snp, indel, mnp, fmtCol, samples, cfg, c.minGQ) == dropNone
			if got != c.want {
				t.Errorf("%s: got %v, want %v", c.name, got, c.want)
			}
		})
	}
}

// ---------------------------------------------------------------------------
// Header parser escaped quotes
// ---------------------------------------------------------------------------

func TestParseFieldDefEscapedQuotes(t *testing.T) {
	body := `ID=QD,Description="Quality \"by, depth\"",Number=1,Type=Float>`
	id, def, ok := parseFieldDef(body)
	if !ok || id != "QD" || def.Number != "1" || def.Type != "Float" {
		t.Fatalf("parseFieldDef failed on escaped quotes: id=%q def=%+v ok=%v", id, def, ok)
	}
}

// ---------------------------------------------------------------------------
// Reuse of an existing filtered VCF & stamp
// ---------------------------------------------------------------------------

func writeStampedVCF(t *testing.T, path, stamp string, samples []string, records ...string) string {
	t.Helper()
	writeVCF(t, path, samples, records...)

	body, err := os.ReadFile(path)
	if err != nil {
		t.Fatal(err)
	}
	stamped := strings.Replace(string(body), "#CHROM",
		"##"+filterStampKey+"="+stamp+"\n#CHROM", 1)
	if err := os.WriteFile(path, []byte(stamped), 0644); err != nil {
		t.Fatal(err)
	}
	return path
}

func TestFilterStampSeparatesSettings(t *testing.T) {
	base := filterStamp(gatkDefaults(), "gatk", 20)

	changed := gatkDefaults()
	changed.SNP_QD_Min = 4.0

	light := gatkDefaults()
	light.LightFilter = true

	cases := []struct {
		name  string
		stamp string
	}{
		{"one threshold changed", filterStamp(changed, "gatk", 20)},
		{"light filtering", filterStamp(light, "gatk", 20)},
		{"other caller profile", filterStamp(gatkDefaults(), "deepvariant", 20)},
		{"other minGQ", filterStamp(gatkDefaults(), "gatk", 30)},
	}
	for _, c := range cases {
		if c.stamp == base {
			t.Errorf("%s: stamp is unchanged (%s), so a rerun would reuse the wrong VCF", c.name, c.stamp)
		}
	}

	if filterStamp(gatkDefaults(), "gatk", 20) != base {
		t.Error("the same settings must stamp identically, or nothing is ever reused")
	}
}

func TestStaleFilteredVcf(t *testing.T) {
	stamp := filterStamp(gatkDefaults(), "gatk", 20)
	record := "A01\t100\t.\tA\tG\t500\t.\t" + goodInfo + "\tGT\t0/1\t0/0"

	opts := Options{SkipVerification: true}

	cases := []struct {
		name     string
		joint    []string
		filtered []string
		stamp    string
		reuse    bool
	}{
		{"same samples and settings", []string{"S1", "S2"}, []string{"S1", "S2"}, stamp, true},
		{"samples in a different order", []string{"S1", "S2"}, []string{"S2", "S1"}, stamp, true},
		{"a sample was added", []string{"S1", "S2", "S3"}, []string{"S1", "S2"}, stamp, false},
		{"a sample was dropped", []string{"S1"}, []string{"S1", "S2"}, stamp, false},
		{"thresholds changed", []string{"S1", "S2"}, []string{"S1", "S2"},
			filterStamp(gatkDefaults(), "deepvariant", 20), false},
		{"no stamp at all", []string{"S1", "S2"}, []string{"S1", "S2"}, "", false},
	}

	for _, c := range cases {
		t.Run(c.name, func(t *testing.T) {
			dir := t.TempDir()

			jointRecord := "A01\t100\t.\tA\tG\t500\t.\t" + goodInfo + "\tGT" +
				strings.Repeat("\t0/1", len(c.joint))
			joint := writeVCF(t, filepath.Join(dir, "cohort.vcf"), c.joint, jointRecord)

			filtered := filepath.Join(dir, "cohort.hard_filtered.vcf")
			if c.stamp == "" {
				writeVCF(t, filtered, c.filtered, record)
			} else {
				writeStampedVCF(t, filtered, c.stamp, c.filtered, record)
			}

			why := staleFilteredVcf(opts, joint, filtered, stamp)
			if c.reuse && why != "" {
				t.Errorf("expected reuse, got refused: %s", why)
			}
			if !c.reuse && why == "" {
				t.Error("expected the filtered VCF to be rebuilt, but it was accepted for reuse")
			}
		})
	}
}

func TestVcfHeaderValueMissingKey(t *testing.T) {
	path := writeVCF(t, filepath.Join(t.TempDir(), "plain.vcf"), []string{"S1"},
		"A01\t100\t.\tA\tG\t500\t.\t"+goodInfo+"\tGT\t0/1")

	got, err := vcfHeaderValue(path, filterStampKey)
	if err != nil {
		t.Fatal(err)
	}
	if got != "" {
		t.Errorf("expected no stamp, got %q", got)
	}
}

// ---------------------------------------------------------------------------
// End-to-end FilterVcf: passing VCF, rejected lowqual VCF, pure-Go .tbi, reuse
// ---------------------------------------------------------------------------

func TestFilterVcfWritesPassingRejectedAndTabixAndReuses(t *testing.T) {
	dir := t.TempDir()
	in := writeVCF(t, filepath.Join(dir, "cohort.vcf"), []string{"S1", "S2"},
		"A01\t100\t.\tA\tG\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60\t0/0:60",            // pass
		"A01\t200\t.\tA\tG\t5\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60\t0/0:60",              // fail QUAL
		"A01\t300\t.\tA\tG\t500\tLowQual\t"+goodInfo+"\tGT:GQ\t0/1:60\t0/0:60",         // fail FILTER
		"A01\t400\t.\tA\t.\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/0:60\t0/0:60",            // non-variant skipped
		"A01\t500\t.\tAT\tA\t500\tPASS\tQD=10;FS=120;SOR=2\tGT:GQ\t0/1:60\t0/0:60",     // pass indel
	)

	opts := Options{Caller: "gatk", HardFilter: gatkDefaults(), MinGQ: 20, SkipVerification: true}

	first, err := FilterVcf(opts, in)
	if err != nil {
		t.Fatalf("first run: %v", err)
	}
	wantFiltered := filepath.Join(dir, "cohort.hard_filtered.vcf.gz")
	wantRejected := filepath.Join(dir, "cohort.lowqual.vcf.gz")
	if first != wantFiltered {
		t.Fatalf("output path = %q, want %q", first, wantFiltered)
	}

	// Verify passing records.
	passed := readVCFRecords(t, wantFiltered)
	if len(passed) != 2 {
		t.Fatalf("passed = %d records, want 2: %v", len(passed), passed)
	}
	// Verify rejected records written to .lowqual.vcf.gz.
	rejected := readVCFRecords(t, wantRejected)
	if len(rejected) != 2 {
		t.Fatalf("rejected = %d records, want 2 (pos 200, 300): %v", len(rejected), rejected)
	}
	// Verify stamp round-tripped into the output header.
	wantStamp := filterStamp(gatkDefaults(), "gatk", 20)
	gotStamp, err := vcfHeaderValue(wantFiltered, filterStampKey)
	if err != nil {
		t.Fatal(err)
	}
	if gotStamp != wantStamp {
		t.Fatalf("stamp mismatch:\n got %q\nwant %q", gotStamp, wantStamp)
	}
	// Verify .tbi exists and is readable.
	if _, err := os.Stat(wantFiltered + ".tbi"); err != nil {
		t.Fatalf("missing .tbi: %v", err)
	}

	// Reuse check: unchanged settings must not rewrite the file.
	before := modTime(t, first)
	if _, err := FilterVcf(opts, in); err != nil {
		t.Fatalf("second run: %v", err)
	}
	if got := modTime(t, first); !got.Equal(before) {
		t.Error("unchanged settings rewrote the filtered VCF instead of reusing it")
	}

	// Changed threshold must rebuild.
	time.Sleep(10 * time.Millisecond)
	tighter := opts
	tighter.HardFilter.SNP_QUAL_Min = 1000
	if _, err := FilterVcf(tighter, in); err != nil {
		t.Fatalf("third run: %v", err)
	}
	if got := modTime(t, first); got.Equal(before) {
		t.Error("a changed threshold reused the previous filtered VCF")
	}
	// With SNP_QUAL_Min=1000, pos 100 (SNP QUAL=500) moves to rejected, leaving only pos 500 (indel).
	if got := readVCFRecords(t, wantFiltered); len(got) != 1 {
		t.Fatalf("after tighter SNP_QUAL_Min: passed = %d, want 1", len(got))
	}
	if got := readVCFRecords(t, wantRejected); len(got) != 3 {
		t.Fatalf("after tighter SNP_QUAL_Min: rejected = %d, want 3", len(got))
	}
}

func TestFilterVcfDeepVariantEndToEnd(t *testing.T) {
	dir := t.TempDir()
	in := writeVCF(t, filepath.Join(dir, "dv.vcf"), []string{"S1", "S2"},
		"A01\t100\t.\tA\tG\t500\tPASS\t.\tGT:GQ\t0/1:60\t0/0:5", // pass
		"A01\t200\t.\tA\tG\t500\tPASS\t.\tGT:GQ\t0/1:5\t0/0:9",  // fail GQ
		"A01\t300\t.\tA\tG\t5\tPASS\t.\tGT:GQ\t0/1:60\t0/1:60",  // fail QUAL
	)
	opts := Options{Caller: "deepvariant", HardFilter: gatkDefaults(), MinGQ: 20, SkipVerification: true}
	out, err := FilterVcf(opts, in)
	if err != nil {
		t.Fatalf("DeepVariant FilterVcf: %v", err)
	}
	if passed := readVCFRecords(t, out); len(passed) != 1 {
		t.Fatalf("DeepVariant passed = %d, want 1", len(passed))
	}
	if rejected := readVCFRecords(t, filepath.Join(dir, "dv.lowqual.vcf.gz")); len(rejected) != 2 {
		t.Fatalf("DeepVariant rejected = %d, want 2", len(rejected))
	}
}

func TestFilterVcfTabixIndexIsQueryable(t *testing.T) {
	dir := t.TempDir()
	inPath := filepath.Join(dir, "many.vcf")
	var b strings.Builder
	b.WriteString("##fileformat=VCFv4.2\n")
	b.WriteString("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
	const n = 20000
	for _, c := range []string{"chr1", "chr2"} {
		for i := 1; i <= n; i++ {
			fmt.Fprintf(&b, "%s\t%d\t.\tA\tT\t60\tPASS\t%s\tGT:GQ\t0/1:60\n", c, i*10, goodInfo)
		}
	}
	if err := os.WriteFile(inPath, []byte(b.String()), 0644); err != nil {
		t.Fatal(err)
	}

	opts := Options{Caller: "gatk", HardFilter: gatkDefaults(), SkipVerification: true}
	vcfPath, err := FilterVcf(opts, inPath)
	if err != nil {
		t.Fatal(err)
	}

	tf, err := os.Open(vcfPath + ".tbi")
	if err != nil {
		t.Fatalf("open .tbi: %v", err)
	}
	defer tf.Close()
	tgz, err := gzip.NewReader(tf)
	if err != nil {
		t.Fatal(err)
	}
	idx, err := tabix.ReadFrom(tgz)
	if err != nil {
		t.Fatalf("read .tbi: %v", err)
	}
	vf, err := os.Open(vcfPath)
	if err != nil {
		t.Fatal(err)
	}
	defer vf.Close()
	bz, err := bgzf.NewReader(vf, 1)
	if err != nil {
		t.Fatal(err)
	}

	for _, q := range []struct {
		chrom    string
		beg, end int
	}{
		{"chr1", 0, 1000},
		{"chr1", 99_995, 105_000},
		{"chr2", 0, 100},
		{"chr2", 123_450, 123_560},
	} {
		chunks, err := idx.Chunks(q.chrom, q.beg, q.end)
		if err != nil {
			t.Fatalf("%v: %v", q, err)
		}
		cr, err := index.NewChunkReader(bz, chunks)
		if err != nil {
			t.Fatal(err)
		}
		got := 0
		sc := bufio.NewScanner(cr)
		for sc.Scan() {
			f := strings.SplitN(sc.Text(), "\t", 3)
			var pos int
			fmt.Sscan(f[1], &pos)
			if f[0] == q.chrom && pos-1 >= q.beg && pos-1 < q.end {
				got++
			}
		}
		want := 0
		for p := 10; p <= n*10; p += 10 {
			if p-1 >= q.beg && p-1 < q.end {
				want++
			}
		}
		if got != want {
			t.Errorf("%s:%d-%d: index returned %d records, want %d", q.chrom, q.beg, q.end, got, want)
		}
	}
}

func TestFilterVcfLargeCoordinatesShortCircuitsTBIAndWritesCSI(t *testing.T) {
	dir := t.TempDir()
	// Position 600,000,000 exceeds the 2^29 bp (~536.8 Mb) .tbi limit (e.g. onion).
	in := writeVCF(t, filepath.Join(dir, "onion.vcf"), []string{"S1"},
		"Chr1\t1000\t.\tA\tG\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60",
		"Chr1\t600000000\t.\tC\tT\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60",
		"Chr1\t600000100\t.\tG\tA\t5\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60",
	)
	opts := Options{Caller: "gatk", HardFilter: gatkDefaults(), SkipVerification: true}
	out, err := FilterVcf(opts, in)
	if err != nil {
		t.Fatalf("FilterVcf on >2^29 bp contig failed: %v", err)
	}
	if passed := readVCFRecords(t, out); len(passed) != 2 {
		t.Fatalf("passed = %d, want 2", len(passed))
	}
	if rejected := readVCFRecords(t, filepath.Join(dir, "onion.lowqual.vcf.gz")); len(rejected) != 1 {
		t.Fatalf("rejected = %d, want 1", len(rejected))
	}
	if _, err := os.Stat(out + ".tbi"); err == nil {
		t.Fatal("unexpected .tbi written for coordinates > 2^29 bp")
	}
	if _, err := exec.LookPath("tabix"); err == nil {
		if _, err := os.Stat(out + ".csi"); err != nil {
			t.Fatalf("expected .csi fallback index when tabix is available: %v", err)
		}
	}
}

func TestFilterVcfToPlainVCF(t *testing.T) {
	dir := t.TempDir()
	in := writeVCF(t, filepath.Join(dir, "onion.raw.vcf"), []string{"S1"},
		"Chr1\t600000000\t.\tC\tT\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60",
		"Chr1\t600000100\t.\tG\tA\t5\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60",
	)
	outPath := filepath.Join(dir, "onion.raw.hard_filtered.vcf")
	opts := Options{Caller: "gatk", HardFilter: gatkDefaults(), SkipVerification: true}
	got, err := FilterVcfTo(opts, in, outPath)
	if err != nil {
		t.Fatalf("FilterVcfTo plain .vcf failed: %v", err)
	}
	if got != outPath {
		t.Fatalf("got %q, want %q", got, outPath)
	}
	raw, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.HasPrefix(string(raw), "##fileformat=VCFv4.2\n") {
		t.Fatalf("plain output does not look like uncompressed VCF: %q", string(raw[:min(len(raw), 40)]))
	}
	if passed := readVCFRecords(t, outPath); len(passed) != 1 {
		t.Fatalf("plain passed = %d, want 1", len(passed))
	}
	if rejected := readVCFRecords(t, filepath.Join(dir, "onion.raw.lowqual.vcf.gz")); len(rejected) != 1 {
		t.Fatalf("rejected = %d, want 1", len(rejected))
	}
	if _, err := os.Stat(outPath + ".tbi"); err == nil {
		t.Fatal("plain .vcf output should not have a .tbi index")
	}
}

func modTime(t *testing.T, path string) time.Time {
	t.Helper()
	fi, err := os.Stat(path)
	if err != nil {
		t.Fatal(err)
	}
	return fi.ModTime()
}

func TestFilterVcfRebuildsWhenInputChangesWithSameSamples(t *testing.T) {
	dir := t.TempDir()
	in := writeVCF(t, filepath.Join(dir, "cohort.vcf"), []string{"S1", "S2"},
		"A01\t100\t.\tA\tG\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60\t0/0:60",
	)
	opts := Options{Caller: "gatk", HardFilter: gatkDefaults(), MinGQ: 20, SkipVerification: true}

	out, err := FilterVcf(opts, in)
	if err != nil {
		t.Fatalf("first FilterVcf: %v", err)
	}
	if got := readVCFRecords(t, out); len(got) != 1 {
		t.Fatalf("passed = %d, want 1", len(got))
	}

	// Rebuild input cohort.vcf with the SAME samples (S1, S2) but an additional
	// chromosome/variant (simulating a repaired gVCF or newly merged chromosome).
	time.Sleep(10 * time.Millisecond)
	writeVCF(t, in, []string{"S1", "S2"},
		"A01\t100\t.\tA\tG\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60\t0/0:60",
		"A02\t200\t.\tC\tT\t500\tPASS\t"+goodInfo+"\tGT:GQ\t0/0:60\t0/1:60",
	)

	if _, err := FilterVcf(opts, in); err != nil {
		t.Fatalf("second FilterVcf after input update: %v", err)
	}
	if got := readVCFRecords(t, out); len(got) != 2 {
		t.Fatalf("expected updated input to invalidate stale filtered VCF; got %d records, want 2", len(got))
	}
}

func TestLowqualVcfCarriesFilterReasonTagsAndHeaders(t *testing.T) {
	dir := t.TempDir()
	in := writeVCF(t, filepath.Join(dir, "tags.vcf"), []string{"S1", "S2"},
		"A01\t100\t.\tA\tG\t5\tPASS\t"+goodInfo+"\tGT:GQ\t0/1:60\t0/0:60",                       // LowQUAL
		"A01\t200\t.\tA\tG\t500\t.\tQD=0.5;FS=1.0;SOR=0.5;MQ=60\tGT:GQ\t0/1:60\t0/0:60",         // LowQD
		"A01\t300\t.\tA\tG\t500\tPASS\tQD=20;FS=99.0;SOR=0.5;MQ=60\tGT:GQ\t0/1:60\t0/0:60",      // HighFS
		"A01\t400\t.\tA\tG\t500\tRefCall\t"+goodInfo+"\tGT:GQ\t0/1:60\t0/0:60",                  // preserves RefCall
	)

	opts := Options{Caller: "gatk", HardFilter: gatkDefaults(), SkipVerification: true}
	if _, err := FilterVcf(opts, in); err != nil {
		t.Fatalf("FilterVcf: %v", err)
	}

	rejPath := filepath.Join(dir, "tags.lowqual.vcf.gz")
	recs := readVCFRecords(t, rejPath)
	if len(recs) != 4 {
		t.Fatalf("got %d rejected records, want 4: %v", len(recs), recs)
	}
	wantFilters := []string{"LowQUAL", "LowQD", "HighFS", "RefCall"}
	for i, rec := range recs {
		cols := strings.Split(rec, "\t")
		if cols[6] != wantFilters[i] {
			t.Errorf("record %d FILTER = %q, want %q (line: %s)", i, cols[6], wantFilters[i], rec)
		}
	}

	// Verify ##FILTER definitions exist in .lowqual.vcf.gz header and no .tmp files remain.
	r, cleanup, err := openVCFHeader(rejPath)
	if err != nil {
		t.Fatal(err)
	}
	defer cleanup()
	var hdrLines strings.Builder
	sc := bufio.NewScanner(r)
	for sc.Scan() {
		line := sc.Text()
		if !strings.HasPrefix(line, "#") {
			break
		}
		hdrLines.WriteString(line + "\n")
	}
	for _, wantID := range []string{"ID=LowQUAL", "ID=LowQD", "ID=HighFS", "ID=LowGQ"} {
		if !strings.Contains(hdrLines.String(), wantID) {
			t.Errorf(".lowqual.vcf.gz header missing %s", wantID)
		}
	}

	entries, err := os.ReadDir(dir)
	if err != nil {
		t.Fatal(err)
	}
	for _, e := range entries {
		if strings.Contains(e.Name(), ".tmp") {
			t.Errorf("leftover temp file %q in %s", e.Name(), dir)
		}
	}
}

func TestDeepVariantSpanningDeletionDoesNotRescueLowGQAlt(t *testing.T) {
	dir := t.TempDir()
	// Allele 1 = G (true SNP), Allele 2 = * (spanning deletion).
	// S1 carries G with low GQ=5; S2 carries only * (0/2) with high GQ=99.
	in := writeVCF(t, filepath.Join(dir, "dv_star.vcf"), []string{"S1", "S2"},
		"A01\t100\t.\tA\tG,*\t500\tPASS\t.\tGT:GQ\t0/1:5\t0/2:99",
	)
	opts := Options{Caller: "deepvariant", HardFilter: gatkDefaults(), MinGQ: 20, SkipVerification: true}
	out, err := FilterVcf(opts, in)
	if err != nil {
		t.Fatalf("FilterVcf: %v", err)
	}
	if passed := readVCFRecords(t, out); len(passed) != 0 {
		t.Fatalf("spanning deletion carrier should not rescue low-GQ SNP; got %v", passed)
	}
	rej := readVCFRecords(t, filepath.Join(dir, "dv_star.lowqual.vcf.gz"))
	if len(rej) != 1 || strings.Split(rej[0], "\t")[6] != "LowGQ" {
		t.Fatalf("expected rejected record tagged LowGQ, got: %v", rej)
	}
}

func TestFilterWorkerBudgets(t *testing.T) {
	for _, procs := range []int{0, 1, 2, 4, 16, 64} {
		fw, pw, rw := filterWorkerBudgets(procs)
		if fw < 1 || pw < 1 || rw < 1 {
			t.Errorf("procs=%d gave non-positive worker count: %d/%d/%d", procs, fw, pw, rw)
		}
		if procs >= 4 && fw+pw+rw > procs*2 {
			t.Errorf("procs=%d oversubscribed workers: %d+%d+%d", procs, fw, pw, rw)
		}
	}
}
