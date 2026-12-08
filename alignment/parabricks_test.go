package alignment

import (
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"

	"github.com/gmaffy/genome-whisperer/utils"
)

func TestReadGroupMatchesCPUAligners(t *testing.T) {
	if got := ReadGroup("S1", "S1_1"); got != `@RG\tID:S1.1\tSM:S1\tLB:S1_1\tPL:BGISEQ\tPU:S1.1` {
		t.Errorf("ReadGroup = %s", got)
	}
}

func TestFq2BamArgs(t *testing.T) {
	args := Fq2BamArgs("/r/a_1.fq.gz", "/r/a_2.fq.gz", "/g/ref.fa", "S1", "S1_1", "/b/S1.RGMD.bam", "/t", true)
	i := slices.Index(args, "--in-fq")
	if i < 0 || args[i+1] != "/r/a_1.fq.gz" || args[i+2] != "/r/a_2.fq.gz" || args[i+3] != ReadGroup("S1", "S1_1") {
		t.Errorf("--in-fq must be fwd, rev, read group: %v", args)
	}
	joined := strings.Join(args, " ")
	for _, want := range []string{"--ref /g/ref.fa", "--out-bam /b/S1.RGMD.bam",
		"--out-duplicate-metrics /b/S1.RGMD.metrics.txt", "--bwa-options=-M -Y", "--tmp-dir /t", "--low-memory"} {
		if !strings.Contains(joined, want) {
			t.Errorf("fq2bam args missing %q: %s", want, joined)
		}
	}
	if strings.Contains(joined, "--no-markdups") {
		t.Error("fq2bam must mark duplicates")
	}
}

func TestPBBqsrArgsRepeatKnownSites(t *testing.T) {
	args := PBBqsrArgs("/g/ref.fa", "/b/in.bam", []string{"/k/a.vcf.gz", "/k/b.vcf.gz"}, "/b/t.txt", "/t")
	if n := strings.Count(strings.Join(args, " "), "--knownSites"); n != 2 {
		t.Errorf("want --knownSites twice, got %d: %v", n, args)
	}
	apply := strings.Join(PBApplyBqsrArgs("/g/ref.fa", "/b/in.bam", "/b/t.txt", "/b/out.bam", "/t"), " ")
	if !strings.Contains(apply, "--in-recal-file /b/t.txt") || !strings.Contains(apply, "--out-bam /b/out.bam") {
		t.Errorf("applybqsr args: %s", apply)
	}
	hc := strings.Join(PBHaplotypeCallerArgs("/g/ref.fa", "/b/in.bam", "/b/raw.vcf.gz", "/t", false), " ")
	if strings.Contains(hc, "--gvcf") || strings.Contains(hc, "--htvc-low-memory") {
		t.Errorf("bootstrap call is a plain VCF without low-memory: %s", hc)
	}
}

func TestHasBwaIndex(t *testing.T) {
	ref := filepath.Join(t.TempDir(), "ref.fa")
	if HasBwaIndex(ref) {
		t.Error("no index files, reported present")
	}
	for _, f := range BwaIndexFiles(ref)[:4] {
		_ = os.WriteFile(f, []byte("x"), 0o644)
	}
	if HasBwaIndex(ref) {
		t.Error("missing .sa, reported present")
	}
	_ = os.WriteFile(ref+".sa", []byte("x"), 0o644)
	if !HasBwaIndex(ref) {
		t.Error("complete index reported missing")
	}
	// A bwa-mem2 index alone is not enough.
	ref2 := filepath.Join(t.TempDir(), "ref.fa")
	_ = os.WriteFile(ref2+".bwt.2bit.64", []byte("x"), 0o644)
	if HasBwaIndex(ref2) {
		t.Error("bwa-mem2 index accepted as a BWA index")
	}
}

// fakeTools puts fake docker, samtools, gatk, bwa-mem2 and bcftools on PATH.
// docker plays pbrun and writes the files the tool would; FAKE_DOCKER_FAIL=1
// makes it fail. gatk and bwa-mem2 record that they ran and fail, so a test
// can tell whether the CPU route was taken.
func fakeTools(t *testing.T) string {
	t.Helper()
	bin := t.TempDir()
	log := filepath.Join(bin, "calls.log")
	rec := `printf "%s %s\n" "$(basename "$0")" "$*" >> "` + log + `"`
	scripts := map[string]string{
		"docker": rec + `
[ "$FAKE_DOCKER_FAIL" = 1 ] && exit 1
tool=""; prev=""; outbam=""; outvar=""; recal=""; metrics=""
for a in "$@"; do
  case "$prev" in
    pbrun) tool="$a" ;; --out-bam) outbam="$a" ;; --out-variants) outvar="$a" ;;
    --out-recal-file) recal="$a" ;; --out-duplicate-metrics) metrics="$a" ;;
  esac
  prev="$a"
done
case "$tool" in
  fq2bam|applybqsr) echo bam > "$outbam"; echo bai > "$outbam.bai" ;;
  bqsr) echo table > "$recal" ;;
  haplotypecaller) echo vcf > "$outvar"; echo tbi > "$outvar.tbi" ;;
esac
[ -n "$metrics" ] && echo metrics > "$metrics"
exit 0`,
		"samtools": rec + "\nexit 0",
		"gatk":     rec + "\nexit 1",
		"bwa-mem2": rec + "\nexit 1",
	}
	for name, body := range scripts {
		if err := os.WriteFile(filepath.Join(bin, name), []byte("#!/bin/sh\n"+body+"\n"), 0o755); err != nil {
			t.Fatal(err)
		}
	}
	t.Setenv("PATH", bin+string(os.PathListSeparator)+os.Getenv("PATH"))
	t.Setenv("GENOME_WHISPERER_TMPDIR", t.TempDir())
	t.Setenv("FAKE_DOCKER_FAIL", "0")
	t.Cleanup(func() { SetGPU(nil) })
	return log
}

func readCalls(t *testing.T, log string) string {
	t.Helper()
	b, _ := os.ReadFile(log)
	return string(b)
}

func gpuFor(required bool) *utils.Parabricks {
	pb := utils.NewParabricks("img:1", []utils.GPUInfo{{Index: 0}}, 1, false)
	pb.Required = required
	return pb
}

// refWithIndex writes a reference, its .fai (one contig of length n) and,
// optionally, a classic BWA index.
func refWithIndex(t *testing.T, n int64, bwaIndex bool) string {
	t.Helper()
	ref := filepath.Join(t.TempDir(), "ref.fa")
	_ = os.WriteFile(ref, []byte(">c1\nACGT\n"), 0o644)
	_ = os.WriteFile(ref+".fai", []byte("c1\t"+strconv.FormatInt(n, 10)+"\t4\t4\t5\n"), 0o644)
	if bwaIndex {
		for _, f := range BwaIndexFiles(ref) {
			_ = os.WriteFile(f, []byte("x"), 0o644)
		}
	}
	return ref
}

func TestGpuForRef(t *testing.T) {
	t.Cleanup(func() { SetGPU(nil) })
	small, long := refWithIndex(t, 1000, false), refWithIndex(t, 1<<29, false)

	if pb, err := gpuForRef(small); pb != nil || err != nil {
		t.Errorf("no SetGPU must mean CPU: %v %v", pb, err)
	}
	SetGPU(gpuFor(false))
	if pb, _ := gpuForRef(small); pb == nil {
		t.Error("auto on an ordinary reference should use the GPU")
	}
	if pb, err := gpuForRef(long); pb != nil || err != nil {
		t.Errorf("auto on a >512 Mb contig should use the CPU: %v %v", pb, err)
	}
	SetGPU(gpuFor(true))
	if _, err := gpuForRef(long); err == nil {
		t.Error("on with a >512 Mb contig must be an error")
	}
}

func TestRunAlignReadsInlineUsesFq2Bam(t *testing.T) {
	log := fakeTools(t)
	SetGPU(gpuFor(true))
	ref := refWithIndex(t, 1000, true)
	dir := t.TempDir()
	fwd, rev := filepath.Join(dir, "r1.fq.gz"), filepath.Join(dir, "r2.fq.gz")
	_ = os.WriteFile(fwd, []byte("x"), 0o644)
	_ = os.WriteFile(rev, []byte("x"), 0o644)
	out := filepath.Join(dir, "out")
	runLog := filepath.Join(dir, "alignment.log")

	if _, err := RunAlignReads(ref, fwd, rev, "", "S1", "L1", out, 2, "bwa-mem2", nil, false, false, runLog, "", "INFO", false, "bam"); err != nil {
		t.Fatal(err)
	}
	rgmd := filepath.Join(out, "S1", "S1.RGMD.bam")
	for _, want := range []string{rgmd, filepath.Join(out, "S1", "S1.RGMD.metrics.txt")} {
		if _, err := os.Stat(want); err != nil {
			t.Errorf("missing %s", want)
		}
	}
	got := readCalls(t, log)
	if !strings.Contains(got, "pbrun fq2bam") || strings.Contains(got, "bwa-mem2 ") || strings.Contains(got, "gatk ") {
		t.Errorf("expected fq2bam only, no bwa-mem2 or gatk MarkDuplicates:\n%s", got)
	}
	logged := utils.ParseLogFile(runLog)
	if !utils.StageHasCompleted(logged, "BWA_MEM", "S1", "ALL") || !utils.StageHasCompleted(logged, "MARK_DUPLICATES", "S1", "ALL") {
		t.Error("fq2bam must record BWA_MEM and MARK_DUPLICATES as completed, for resume")
	}
}

func TestRunAlignReadsFallsBackWhenBwaIndexCannotBeBuilt(t *testing.T) {
	log := fakeTools(t)
	// A bwa that fails, so the BWA index cannot be built.
	if err := os.WriteFile(filepath.Join(filepath.Dir(log), "bwa"), []byte("#!/bin/sh\nexit 1\n"), 0o755); err != nil {
		t.Fatal(err)
	}
	SetGPU(gpuFor(false))
	ref := refWithIndex(t, 1000, false)
	dir := t.TempDir()
	_, err := RunAlignReads(ref, filepath.Join(dir, "r1"), filepath.Join(dir, "r2"), "", "S1", "L1", dir, 2, "bwa-mem2", nil, false, false, filepath.Join(dir, "a.log"), "", "INFO", false, "bam")
	if err == nil {
		t.Fatal("the fake bwa-mem2 fails, so the CPU route should report an error")
	}
	got := readCalls(t, log)
	if strings.Contains(got, "pbrun fq2bam") || !strings.Contains(got, "bwa-mem2 ") {
		t.Errorf("without a BWA index, auto should align on the CPU:\n%s", got)
	}
}

func TestRecalibrateOnGPUAndResume(t *testing.T) {
	log := fakeTools(t)
	SetGPU(gpuFor(false))
	ref := refWithIndex(t, 1000, false)
	dir := t.TempDir()
	bam := filepath.Join(dir, "S1.RGMD.bam")
	ks := filepath.Join(dir, "ks.vcf.gz")
	_ = os.WriteFile(bam, []byte("x"), 0o644)
	_ = os.WriteFile(ks, []byte("x"), 0o644)
	runLog := filepath.Join(dir, "bqsr.log")

	out, err := Recalibrate(ref, bam, []string{ks}, runLog, false)
	if err != nil {
		t.Fatal(err)
	}
	if out != filepath.Join(dir, "S1.RGMD_bqsr.bam") {
		t.Errorf("output %s; must match the CPU name", out)
	}
	got := readCalls(t, log)
	if !strings.Contains(got, "pbrun bqsr") || !strings.Contains(got, "pbrun applybqsr") || strings.Contains(got, "gatk ") {
		t.Errorf("expected bqsr + applybqsr and no gatk:\n%s", got)
	}

	// A resumed run returns straight away rather than starting the CPU QC pass.
	_ = os.Remove(log)
	if _, err := Recalibrate(ref, bam, []string{ks}, runLog, false); err != nil {
		t.Fatal(err)
	}
	if got := readCalls(t, log); got != "" {
		t.Errorf("resume re-ran tools:\n%s", got)
	}
}

func TestRecalibrateGPUFailure(t *testing.T) {
	log := fakeTools(t)
	t.Setenv("FAKE_DOCKER_FAIL", "1")
	ref := refWithIndex(t, 1000, false)
	dir := t.TempDir()
	bam := filepath.Join(dir, "S1.RGMD.bam")
	_ = os.WriteFile(bam, []byte("x"), 0o644)

	SetGPU(gpuFor(true))
	if _, err := Recalibrate(ref, bam, []string{"ks.vcf.gz"}, filepath.Join(dir, "on.log"), false); err == nil {
		t.Error("--gpu on must report the GPU failure")
	}
	if strings.Contains(readCalls(t, log), "gatk ") {
		t.Error("--gpu on fell back to gatk")
	}

	SetGPU(gpuFor(false))
	_, _ = Recalibrate(ref, bam, []string{"ks.vcf.gz"}, filepath.Join(dir, "auto.log"), false)
	if !strings.Contains(readCalls(t, log), "gatk BaseRecalibrator") {
		t.Error("--gpu auto did not fall back to gatk BaseRecalibrator")
	}
}

func TestCreateKnownVariantsCallsOnGPU(t *testing.T) {
	log := fakeTools(t)
	SetGPU(gpuFor(true))
	ref := refWithIndex(t, 1000, false)
	dir := t.TempDir()
	bam := filepath.Join(dir, "S1.RGMD.bam")
	_ = os.WriteFile(bam, []byte("x"), 0o644)

	// SelectVariants runs on gatk next, which the fake fails: only the call is checked.
	_, _ = CreateKnownVariants(ref, bam, filepath.Join(dir, "ckv.log"), "INFO", false)
	got := readCalls(t, log)
	if !strings.Contains(got, "pbrun haplotypecaller") || !strings.Contains(got, "--out-variants "+filepath.Join(dir, "S1.RGMD.raw.vcf.gz")) {
		t.Errorf("bootstrap HaplotypeCaller not run on the GPU:\n%s", got)
	}
	if strings.Contains(got, "gatk HaplotypeCaller") {
		t.Errorf("gatk HaplotypeCaller ran as well:\n%s", got)
	}
}

func TestMinimap2Preset(t *testing.T) {
	for in, want := range map[string]string{"HIFI": "map-pbmm2", "ccs": "map-pbmm2", "ISOSEQ": "splice:hq"} {
		if got, ok := Minimap2Preset(in); !ok || got != want {
			t.Errorf("Minimap2Preset(%s) = %s %v; want %s", in, got, ok, want)
		}
	}
	for _, in := range []string{"SUBREAD", "UNROLLED", ""} {
		if _, ok := Minimap2Preset(in); ok {
			t.Errorf("%s has no Parabricks preset", in)
		}
	}
}

func TestPBMinimap2Args(t *testing.T) {
	args := strings.Join(PBMinimap2Args("/r/s.fq.gz", "/g/ref.fa", "/b/s.sorted.bam", "S1lr", "S1lr_1", "map-pbmm2", "/t", true), " ")
	for _, want := range []string{"--ref /g/ref.fa", "--in-fq /r/s.fq.gz", "--out-bam /b/s.sorted.bam", "--preset map-pbmm2",
		"--read-group-sm S1lr", "--read-group-lb S1lr_1", "--read-group-pl PACBIO", "--tmp-dir /t", "--low-memory"} {
		if !strings.Contains(args, want) {
			t.Errorf("minimap2 args missing %q: %s", want, args)
		}
	}
}
