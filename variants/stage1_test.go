package variants

import (
	"compress/gzip"
	"errors"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"
)

func writeGzipVCF(t *testing.T, path string, samples []string, records ...string) string {
	t.Helper()
	if err := os.MkdirAll(filepath.Dir(path), 0755); err != nil {
		t.Fatal(err)
	}
	f, err := os.Create(path)
	if err != nil {
		t.Fatal(err)
	}
	zw := gzip.NewWriter(f)
	_, _ = zw.Write([]byte("##fileformat=VCFv4.2\n"))
	_, _ = zw.Write([]byte("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + strings.Join(samples, "\t") + "\n"))
	for _, r := range records {
		_, _ = zw.Write([]byte(r + "\n"))
	}
	if err := zw.Close(); err != nil {
		t.Fatal(err)
	}
	if err := f.Close(); err != nil {
		t.Fatal(err)
	}
	return path
}

func TestCheckGvcfCompleteness(t *testing.T) {
	chroms := []SeqInfo{{ID: "Chr01", Len: 1000}, {ID: "Chr02", Len: 800}}
	contigs := []SeqInfo{{ID: "scaf1", Len: 100}}

	complete := map[string][]string{
		"Chr01":   {"s1.Chr01.g.vcf.gz", "s2.Chr01.g.vcf.gz"},
		"Chr02":   {"s1.Chr02.g.vcf.gz", "s2.Chr02.g.vcf.gz"},
		"contigs": {"s1.contigs.g.vcf.gz", "s2.contigs.g.vcf.gz"},
	}
	if err := checkGvcfCompleteness(chroms, contigs, complete, 2, nil); err != nil {
		t.Fatalf("expected complete cohort to pass, got: %v", err)
	}

	failed := []FailedTask{{Sample: "S2", Chrom: "Chr02", Reason: errors.New("OOM")}}
	if err := checkGvcfCompleteness(chroms, contigs, complete, 2, failed); err == nil || !strings.Contains(err.Error(), "S2") {
		t.Fatalf("expected failed task error, got: %v", err)
	}

	missingChrom := map[string][]string{
		"Chr01":   {"s1.Chr01.g.vcf.gz", "s2.Chr01.g.vcf.gz"},
		"Chr02":   {"s1.Chr02.g.vcf.gz"},
		"contigs": {"s1.contigs.g.vcf.gz", "s2.contigs.g.vcf.gz"},
	}
	if err := checkGvcfCompleteness(chroms, contigs, missingChrom, 2, nil); err == nil || !strings.Contains(err.Error(), "Chr02") {
		t.Fatalf("expected incomplete Chr02 error, got: %v", err)
	}
}

func TestCheckPreAndPostMergeCompleteness(t *testing.T) {
	seqsFor := map[string][]SeqInfo{
		"Chr01":   {{ID: "Chr01", Len: 1000}},
		"Chr02":   {{ID: "Chr02", Len: 900}},
		"contigs": {{ID: "ctg1", Len: 100}},
	}
	full := map[string][]string{
		"Chr01":   {"a", "b"},
		"Chr02":   {"a", "b"},
		"contigs": {"a", "b"},
	}
	if err := checkPreMergeCompleteness(seqsFor, full, 2); err != nil {
		t.Fatalf("expected full set to pass: %v", err)
	}

	// Missing Chr02 completely (dropped in Stage 1) must be caught before merging!
	dropped := map[string][]string{
		"Chr01":   {"a", "b"},
		"contigs": {"a", "b"},
	}
	if err := checkPreMergeCompleteness(seqsFor, dropped, 2); err == nil || !strings.Contains(err.Error(), "Chr02 (0/2)") {
		t.Fatalf("expected dropped Chr02 to fail pre-merge check, got: %v", err)
	}

	// Post-merge check: strict mode rejects partial merge; non-strict permits it.
	if err := checkPostMergeCompleteness(true, 2, 3); err == nil {
		t.Fatal("expected strict post-merge check to fail when 2 of 3 merged")
	}
	if err := checkPostMergeCompleteness(false, 2, 3); err != nil {
		t.Fatalf("expected non-strict post-merge check to allow partial merge, got: %v", err)
	}
}

func TestHaplotypeCallerAndDeepVariantArgs(t *testing.T) {
	for _, tc := range []struct {
		avail, workers, wantLo, wantHi int
	}{
		{0, 4, 4, 4},
		{64, 4, 12, 12},
		{32, 8, 3, 3},
		{8, 8, 2, 2},
	} {
		got := gatkCallerHeapGB(tc.avail, tc.workers)
		if got < tc.wantLo || got > tc.wantHi {
			t.Errorf("gatkCallerHeapGB(%d, %d) = %d, want [%d, %d]", tc.avail, tc.workers, got, tc.wantLo, tc.wantHi)
		}
	}

	hcArgs := buildHaplotypeCallerArgs("/path with space/s1.cram", "/ref/g.fa", "Chr01", "/out/s1.Chr01.tmp.g.vcf.gz", "INFO", "/tmp/gw", 6, 8)
	if !slices.Contains(hcArgs, "--native-pair-hmm-threads") || !slices.Contains(hcArgs, "6") {
		t.Errorf("missing --native-pair-hmm-threads 6 in %v", hcArgs)
	}
	if !slices.Contains(hcArgs, "-Xmx8g -XX:ParallelGCThreads=2") {
		t.Errorf("missing bounded java options in %v", hcArgs)
	}

	// Ensure .tmp.g.vcf.gz is never mistaken for S1's finished Chr01 gVCF by findExistingGvcf.
	dir := t.TempDir()
	tmpFile := tempGvcfPath(filepath.Join(dir, "S1.Chr01.g.vcf.gz"))
	if err := os.WriteFile(tmpFile, []byte("partial"), 0644); err != nil {
		t.Fatal(err)
	}
	entries, _ := os.ReadDir(dir)
	if got := findExistingGvcf(map[string][]os.DirEntry{dir: entries}, dir, "S1", "Chr01"); got != "" {
		t.Errorf("findExistingGvcf matched temporary file %q", got)
	}

	dvArgs := buildDeepVariantDockerArgs("/bam", "s1.cram", "/ref", "ref.fa", "/out", "1.10.0", "PACBIO", "Chr01", "s1.tmp.vcf.gz", "s1.tmp.g.vcf.gz", "tmp_s1_Chr01", "1000:1000", 8)
	if !slices.Contains(dvArgs, "--rm") {
		t.Errorf("docker args missing --rm: %v", dvArgs)
	}
	userIdx := slices.Index(dvArgs, "--user")
	if userIdx < 0 || dvArgs[userIdx+1] != "1000:1000" {
		t.Errorf("docker args missing --user 1000:1000: %v", dvArgs)
	}
}

func TestOpenVCFHeaderAndParallelSampleNames(t *testing.T) {
	dir := t.TempDir()
	var paths []string
	var want []string
	for i := range 12 {
		s := "SAMPLE_" + itoa(i)
		want = append(want, s)
		paths = append(paths, writeGzipVCF(t, filepath.Join(dir, s+".g.vcf.gz"), []string{s}))
	}

	got, err := allGvcfSampleNames(paths)
	if err != nil {
		t.Fatalf("allGvcfSampleNames: %v", err)
	}
	if !slices.Equal(got, want) {
		t.Errorf("got %v, want %v", got, want)
	}
}

func TestGlnexusStreamingAndConcatReuseWithFakeTools(t *testing.T) {
	tmp := t.TempDir()
	binDir := filepath.Join(tmp, "bin")
	if err := os.MkdirAll(binDir, 0755); err != nil {
		t.Fatal(err)
	}

	// Fake glnexus_cli: verifies --list file is readable and emits VCF text to stdout.
	glScript := "#!/usr/bin/env bash\n" +
		"set -euo pipefail\n" +
		"list_file=\"\"\n" +
		"while [[ $# -gt 0 ]]; do\n" +
		"  if [[ \"$1\" == \"--list\" ]]; then list_file=\"$2\"; shift 2; else shift; fi\n" +
		"done\n" +
		"if [[ -z \"$list_file\" || ! -s \"$list_file\" ]]; then echo \"missing --list\" >&2; exit 1; fi\n" +
		"printf '##fileformat=VCFv4.2\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tS1\\nChr01\\t10\\t.\\tA\\tG\\t50\\tPASS\\t.\\tGT\\t0/1\\n'\n"
	if err := os.WriteFile(filepath.Join(binDir, "glnexus_cli"), []byte(glScript), 0755); err != nil {
		t.Fatal(err)
	}

	bcfLog := filepath.Join(tmp, "bcftools.log")
	bcfScript := "#!/usr/bin/env bash\n" +
		"echo \"$*\" >> " + bcfLog + "\n" +
		"cmd=\"$1\"; shift\n" +
		"case \"$cmd\" in\n" +
		"  view)\n" +
		"    if [[ \"$1\" == \"-h\" || \"$1\" == \"-u\" ]]; then exit 0; fi\n" +
		"    out=\"\"\n" +
		"    while [[ $# -gt 0 ]]; do\n" +
		"      if [[ \"$1\" == \"-o\" ]]; then out=\"$2\"; shift 2; else shift; fi\n" +
		"    done\n" +
		"    cat > \"$out\"\n" +
		"    ;;\n" +
		"  index)\n" +
		"    mode=\"$1\"\n" +
		"    if [[ \"$mode\" == \"-s\" ]]; then exit 0; fi\n" +
		"    target=\"${@: -1}\"\n" +
		"    if [[ \"$mode\" == \"--tbi\" ]]; then touch \"$target.tbi\"; else touch \"$target.csi\"; fi\n" +
		"    ;;\n" +
		"  concat)\n" +
		"    if [[ \"$1\" == \"--naive\" && \"${FAIL_NAIVE:-0}\" == \"1\" ]]; then\n" +
		"      echo \"naive failed\" >&2; exit 1\n" +
		"    fi\n" +
		"    list=\"\"; out=\"\"\n" +
		"    while [[ $# -gt 0 ]]; do\n" +
		"      case \"$1\" in\n" +
		"        -f) list=\"$2\"; shift 2 ;;\n" +
		"        -o) out=\"$2\"; shift 2 ;;\n" +
		"        *) shift ;;\n" +
		"      esac\n" +
		"    done\n" +
		"    xargs cat < \"$list\" > \"$out\"\n" +
		"    ;;\n" +
		"esac\n"
	if err := os.WriteFile(filepath.Join(binDir, "bcftools"), []byte(bcfScript), 0755); err != nil {
		t.Fatal(err)
	}
	t.Setenv("PATH", binDir+string(os.PathListSeparator)+os.Getenv("PATH"))

	g1 := writeGzipVCF(t, filepath.Join(tmp, "s1.Chr01.g.vcf.gz"), []string{"S1"})
	joint1 := filepath.Join(tmp, "out", "TEST.v1.dv_glnexus.Chr01.joint.vcf.gz")
	if err := os.MkdirAll(filepath.Dir(joint1), 0755); err != nil {
		t.Fatal(err)
	}
	opts := Options{
		Species:      "test",
		RefVer:       "v1",
		Caller:       "deepvariant",
		Merger:       "glnexus",
		LocalWorkDir: filepath.Join(tmp, "work"),
	}
	if err := mergeChromGlnexus(opts, "Chr01", []string{g1}, joint1, "", 8, 4); err != nil {
		t.Fatalf("mergeChromGlnexus failed: %v", err)
	}
	if _, err := os.Stat(joint1); err != nil {
		t.Fatalf("joint VCF missing: %v", err)
	}
	if _, err := os.Stat(joint1 + ".tbi"); err != nil {
		t.Fatalf("joint VCF .tbi missing: %v", err)
	}
	if _, err := os.Stat(strings.TrimSuffix(joint1, ".vcf.gz") + ".bcf"); err == nil {
		t.Errorf("intermediate .bcf should not have been written to JointVcfDir")
	}

	// Test ConcatenateVcfs --naive fallback to multi-threaded concat + fingerprint reuse.
	joint2 := filepath.Join(tmp, "out", "TEST.v1.dv_glnexus.Chr02.joint.vcf.gz")
	if err := os.WriteFile(joint2, []byte("chr2-data\n"), 0644); err != nil {
		t.Fatal(err)
	}
	t.Setenv("FAIL_NAIVE", "1")
	allVcf := filepath.Join(tmp, "out", "TEST.v1.dv_glnexus.all.vcf.gz")
	if _, err := ConcatenateVcfs([]string{joint1, joint2}, allVcf, false); err != nil {
		t.Fatalf("ConcatenateVcfs fallback failed: %v", err)
	}
	if _, err := os.Stat(allVcf + ".tbi"); err != nil {
		t.Errorf("expected concatenated VCF .tbi index: %v", err)
	}

	fp, err := concatFingerprint([]string{joint1, joint2})
	if err != nil {
		t.Fatal(err)
	}
	marker := allVcf + ".concat.done"
	if err := os.WriteFile(marker, []byte(fp), 0644); err != nil {
		t.Fatal(err)
	}
	if !canReuseConcatVcf(opts, allVcf, marker, fp) {
		t.Error("expected canReuseConcatVcf=true when inputs match marker")
	}

	// Modifying joint2 must invalidate concat reuse!
	if err := os.WriteFile(joint2, []byte("chr2-updated-data\n"), 0644); err != nil {
		t.Fatal(err)
	}
	fpAfter, err := concatFingerprint([]string{joint1, joint2})
	if err != nil {
		t.Fatal(err)
	}
	if canReuseConcatVcf(opts, allVcf, marker, fpAfter) {
		t.Error("expected canReuseConcatVcf=false after input joint VCF changed")
	}
}
