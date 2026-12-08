package alignmentdir

import (
	"errors"
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/gmaffy/genome-whisperer/alignment"
	"github.com/gmaffy/genome-whisperer/utils"
)

// fakeTools puts fake docker, samtools, gatk and pbmm2 on PATH.
//
// docker plays pbrun: it records each call in calls.log and writes the files the
// named tool would. FAKE_DOCKER_FAIL=1 makes it fail. samtools only implements
// "index ... -o OUT", and gatk only records that it was called — so a test can
// tell whether the CPU route ran; pbmm2 likewise.
func fakeTools(t *testing.T) (bin string, callsLog string) {
	t.Helper()
	bin = t.TempDir()
	callsLog = filepath.Join(bin, "calls.log")
	scripts := map[string]string{
		"docker": `#!/bin/sh
printf "docker %s\\n" "$*" >> "` + callsLog + `"
[ "$FAKE_DOCKER_FAIL" = 1 ] && exit 1
tool=""; prev=""; outbam=""; outvar=""; recal=""; metrics=""
for a in "$@"; do
  case "$prev" in
    pbrun) tool="$a" ;;
    --out-bam) outbam="$a" ;;
    --out-variants) outvar="$a" ;;
    --out-recal-file) recal="$a" ;;
    --out-duplicate-metrics) metrics="$a" ;;
  esac
  prev="$a"
done
case "$tool" in
  fq2bam|applybqsr|minimap2) echo bam > "$outbam"; echo bai > "$outbam.bai" ;;
  bqsr) echo table > "$recal" ;;
  haplotypecaller) echo vcf > "$outvar"; echo tbi > "$outvar.tbi" ;;
esac
[ -n "$metrics" ] && echo metrics > "$metrics"
exit 0
`,
		"samtools": `#!/bin/sh
echo "samtools $*" >> "` + callsLog + `"
prev=""
for a in "$@"; do [ "$prev" = "-o" ] && echo idx > "$a"; prev="$a"; done
exit 0
`,
		"gatk": `#!/bin/sh
echo "gatk $*" >> "` + callsLog + `"
exit 1
`,
		"pbmm2": `#!/bin/sh
echo "pbmm2 $*" >> "` + callsLog + `"
exit 1
`,
	}
	for name, body := range scripts {
		if err := os.WriteFile(filepath.Join(bin, name), []byte(body), 0o755); err != nil {
			t.Fatal(err)
		}
	}
	t.Setenv("PATH", bin+string(os.PathListSeparator)+os.Getenv("PATH"))
	t.Setenv("GENOME_WHISPERER_TMPDIR", t.TempDir())
	t.Setenv("FAKE_DOCKER_FAIL", "0")
	return bin, callsLog
}

func calls(t *testing.T, log string) string {
	t.Helper()
	b, _ := os.ReadFile(log)
	return string(b)
}

func testGPU(required bool) *utils.Parabricks {
	pb := utils.NewParabricks("img:1", []utils.GPUInfo{{Index: 0}}, 1, false)
	pb.Required = required
	return pb
}

// writeRef writes a reference with a .fai whose one contig has the given length.
func writeRef(t *testing.T, dir string, contigLen int64) string {
	t.Helper()
	ref := filepath.Join(dir, "ref.fa")
	if err := os.WriteFile(ref, []byte(">c1\nACGT\n"), 0o644); err != nil {
		t.Fatal(err)
	}
	fai := fmt.Sprintf("c1\t%d\t4\t4\t5\n", contigLen)
	if err := os.WriteFile(ref+".fai", []byte(fai), 0o644); err != nil {
		t.Fatal(err)
	}
	return ref
}

func TestOnGPU(t *testing.T) {
	boom := errors.New("boom")
	var ran []string
	gpu := func() error { ran = append(ran, "gpu"); return boom }
	cpu := func() error { ran = append(ran, "cpu"); return nil }

	ran = nil
	if err := onGPU(runtimeOpts{}, "S", "step", gpu, cpu); err != nil || strings.Join(ran, ",") != "cpu" {
		t.Errorf("no backend: ran %v err %v", ran, err)
	}
	ran = nil
	if err := onGPU(runtimeOpts{gpu: testGPU(false)}, "S", "step", nil, cpu); err != nil || strings.Join(ran, ",") != "cpu" {
		t.Errorf("no GPU version of the step: ran %v err %v", ran, err)
	}
	ran = nil
	if err := onGPU(runtimeOpts{gpu: testGPU(false)}, "S", "step", gpu, cpu); err != nil || strings.Join(ran, ",") != "gpu,cpu" {
		t.Errorf("auto must fall back: ran %v err %v", ran, err)
	}
	ran = nil
	if err := onGPU(runtimeOpts{gpu: testGPU(true)}, "S", "step", gpu, cpu); !errors.Is(err, boom) || strings.Join(ran, ",") != "gpu" {
		t.Errorf("on must not fall back: ran %v err %v", ran, err)
	}
}

func TestPrepareGPULongContigs(t *testing.T) {
	ref := writeRef(t, t.TempDir(), baiMaxPosition+1)

	opts := runtimeOpts{gpu: testGPU(false)}
	if err := prepareGPU(&opts, ref, true, false); err != nil || opts.gpu.Active() {
		t.Errorf("auto: GPU should be dropped for a >512 Mb contig: active=%v err=%v", opts.gpu.Active(), err)
	}
	opts = runtimeOpts{gpu: testGPU(true)}
	if err := prepareGPU(&opts, ref, true, false); err == nil {
		t.Error("on: a >512 Mb contig must be an error")
	}
}

func TestPrepareGPUBwaIndex(t *testing.T) {
	bin, _ := fakeTools(t)
	dir := t.TempDir()
	ref := writeRef(t, dir, 1000)

	// No index and no bwa to build one: auto keeps BQSR on the GPU only.
	t.Setenv("PATH", bin) // hides any real bwa
	opts := runtimeOpts{gpu: testGPU(false)}
	if err := prepareGPU(&opts, ref, true, false); err != nil || !opts.gpu.Active() || opts.gpuAlign {
		t.Errorf("no index: active=%v gpuAlign=%v err=%v", opts.gpu.Active(), opts.gpuAlign, err)
	}
	opts = runtimeOpts{gpu: testGPU(true)}
	if err := prepareGPU(&opts, ref, true, false); err == nil {
		t.Error("on with no BWA index and no bwa must be an error")
	}

	// With the index present, fq2bam is used.
	for _, f := range alignment.BwaIndexFiles(ref) {
		if err := os.WriteFile(f, []byte("x"), 0o644); err != nil {
			t.Fatal(err)
		}
	}
	opts = runtimeOpts{gpu: testGPU(false)}
	if err := prepareGPU(&opts, ref, true, false); err != nil || !opts.gpuAlign {
		t.Errorf("index present: gpuAlign=%v err=%v", opts.gpuAlign, err)
	}
	// Nothing to align: the index is not needed and not checked.
	opts = runtimeOpts{gpu: testGPU(true)}
	if err := prepareGPU(&opts, writeRef(t, t.TempDir(), 1000), false, false); err != nil || opts.gpuAlign {
		t.Errorf("no alignment queued: gpuAlign=%v err=%v", opts.gpuAlign, err)
	}
}

func TestProcessSampleAlignsWithFq2Bam(t *testing.T) {
	_, log := fakeTools(t)
	dir := t.TempDir()
	ref := writeRef(t, dir, 1000)
	bamDir := filepath.Join(dir, "S1", "bams")
	fwd, rev := filepath.Join(dir, "S1_1.fq.gz"), filepath.Join(dir, "S1_2.fq.gz")
	for _, f := range []string{fwd, rev} {
		if err := os.WriteFile(f, []byte("x"), 0o644); err != nil {
			t.Fatal(err)
		}
	}
	task := sampleTask{
		sample: "S1", bamDir: bamDir, fwd: fwd, rev: rev,
		aligner: "bwa-mem2", dupMarker: alignment.DupMarkerGatk,
		plan: []ProcessingReason{ReasonAlignFromReads},
	}
	opts := runtimeOpts{threads: 2, gpu: testGPU(true), gpuAlign: true}

	res := processSample(task, ref, "INFO", false, true, true, false, nil, opts)
	if !res.success {
		t.Fatalf("processSample failed: %v", res.err)
	}
	rgmd := filepath.Join(bamDir, "S1.RGMD.bam")
	for _, want := range []string{rgmd, filepath.Join(bamDir, "S1.RGMD.metrics.txt")} {
		if _, err := os.Stat(want); err != nil {
			t.Errorf("missing %s", want)
		}
	}
	if _, err := os.Stat(filepath.Join(bamDir, "S1.sorted.bam")); err == nil {
		t.Error("fq2bam route should not write a sorted.bam")
	}
	got := calls(t, log)
	for _, want := range []string{"pbrun fq2bam", `@RG\tID:S1.1\tSM:S1\tLB:S1_1\tPL:BGISEQ\tPU:S1.1`, "--bwa-options=-M -Y", "--out-bam " + rgmd} {
		if !strings.Contains(got, want) {
			t.Errorf("fq2bam call missing %q:\n%s", want, got)
		}
	}
}

func TestRunBQSROnGPU(t *testing.T) {
	_, log := fakeTools(t)
	dir := t.TempDir()
	ref := writeRef(t, dir, 1000)
	input := filepath.Join(dir, "S1.RGMD.bam")
	ks := filepath.Join(dir, "known.vcf.gz")
	for _, f := range []string{input, ks} {
		if err := os.WriteFile(f, []byte("x"), 0o644); err != nil {
			t.Fatal(err)
		}
	}

	out, err := runBQSR(ref, input, dir, []string{ks}, runtimeOpts{threads: 2, gpu: testGPU(false)}, false)
	if err != nil {
		t.Fatal(err)
	}
	if out != filepath.Join(dir, "S1.RGMD_bqsr.bam") {
		t.Errorf("output %s; the GPU route must keep the CPU name", out)
	}
	if _, err := os.Stat(out + ".csi"); err != nil {
		t.Error("recalibrated bam should carry the CSI index BamIndex builds")
	}
	if _, err := os.Stat(out + ".bai"); err == nil {
		t.Error("the .bai applybqsr wrote should be replaced by the CSI")
	}
	got := calls(t, log)
	if !strings.Contains(got, "pbrun bqsr") || !strings.Contains(got, "--knownSites "+ks) || !strings.Contains(got, "pbrun applybqsr") {
		t.Errorf("bqsr/applybqsr not called as expected:\n%s", got)
	}
	if strings.Contains(got, "gatk ") {
		t.Errorf("GPU route ran gatk:\n%s", got)
	}
}

func TestRunBQSRGPUFailure(t *testing.T) {
	_, log := fakeTools(t)
	t.Setenv("FAKE_DOCKER_FAIL", "1")
	dir := t.TempDir()
	ref := writeRef(t, dir, 1000)
	input := filepath.Join(dir, "S1.RGMD.bam")
	if err := os.WriteFile(input, []byte("x"), 0o644); err != nil {
		t.Fatal(err)
	}

	// on: the GPU failure is the result; the CPU is never tried.
	if _, err := runBQSR(ref, input, dir, []string{"ks.vcf.gz"}, runtimeOpts{gpu: testGPU(true)}, false); err == nil {
		t.Fatal("expected an error with --gpu on")
	}
	if strings.Contains(calls(t, log), "gatk ") {
		t.Error("--gpu on fell back to gatk")
	}

	// auto: falls back to gatk (which the fake makes fail, ending the test).
	_, _ = runBQSR(ref, input, dir, []string{"ks.vcf.gz"}, runtimeOpts{gpu: testGPU(false)}, false)
	if !strings.Contains(calls(t, log), "gatk ") {
		t.Error("--gpu auto did not fall back to gatk")
	}
}

func TestBootstrapHaplotypeCallerOnGPU(t *testing.T) {
	_, log := fakeTools(t)
	dir := t.TempDir()
	ref := writeRef(t, dir, 1000)
	input := filepath.Join(dir, "S1.RGMD.bam")
	if err := os.WriteFile(input, []byte("x"), 0o644); err != nil {
		t.Fatal(err)
	}
	// The filter step after it needs a real VCF, so only the call is checked.
	_, _ = createBootstrapKnownSites(ref, input, dir, "INFO", runtimeOpts{gpu: testGPU(true)}, false)
	got := calls(t, log)
	if !strings.Contains(got, "pbrun haplotypecaller") || !strings.Contains(got, "--out-variants "+filepath.Join(dir, "S1.RGMD.raw.vcf.gz")) {
		t.Errorf("bootstrap HaplotypeCaller not run on the GPU:\n%s", got)
	}
	if strings.Contains(got, "gatk ") {
		t.Errorf("bootstrap ran gatk:\n%s", got)
	}
}

func TestGpuReadableBam(t *testing.T) {
	dir := t.TempDir()
	bam := filepath.Join(dir, "S1.RGMD.bam")
	if gpuReadableBam(bam) != "" {
		t.Error("missing bam reported readable")
	}
	_ = os.WriteFile(bam, []byte("x"), 0o644)
	if gpuReadableBam(bam) != "" {
		t.Error("unindexed bam reported readable")
	}
	_ = os.WriteFile(bam+".bai", []byte("x"), 0o644)
	if gpuReadableBam(bam) != bam {
		t.Error("indexed bam not reported readable")
	}
}

func longReadTask(t *testing.T, dir, preset string) sampleTask {
	t.Helper()
	se := filepath.Join(dir, "S1lr.fastq.gz")
	if err := os.WriteFile(se, []byte("x"), 0o644); err != nil {
		t.Fatal(err)
	}
	return sampleTask{
		sample: "S1lr", bamDir: filepath.Join(dir, "S1lr", "bams"), se: se, longRead: true,
		aligner: "pbmm2", preset: preset, dupMarker: alignment.DupMarkerGatk,
		plan: []ProcessingReason{ReasonAlignLongReads},
	}
}

func TestLongReadsAlignWithMinimap2OnGPU(t *testing.T) {
	_, log := fakeTools(t)
	dir := t.TempDir()
	ref := writeRef(t, dir, 1000)
	task := longReadTask(t, dir, "HIFI")

	// MarkDuplicates runs on (fake, failing) gatk afterwards, as on the CPU
	// route, so the sample fails there; the alignment is what is checked.
	_ = processSample(task, ref, "INFO", false, true, true, false, nil, runtimeOpts{threads: 2, gpu: testGPU(true)})

	sorted := filepath.Join(task.bamDir, "S1lr.sorted.bam")
	if _, err := os.Stat(sorted); err != nil {
		t.Errorf("minimap2 should leave %s", sorted)
	}
	if _, err := os.Stat(filepath.Join(task.bamDir, "S1lr.sorted.partial.bam")); err == nil {
		t.Error("partial output left behind")
	}
	got := calls(t, log)
	for _, want := range []string{"pbrun minimap2", "--preset map-pbmm2", "--read-group-sm S1lr", "--read-group-pl PACBIO", "--out-bam " + filepath.Join(task.bamDir, "S1lr.sorted.partial.bam")} {
		if !strings.Contains(got, want) {
			t.Errorf("minimap2 call missing %q:\n%s", want, got)
		}
	}
	if strings.Contains(got, "pbmm2 align") {
		t.Errorf("pbmm2 ran as well:\n%s", got)
	}
	if !strings.Contains(got, "MarkDuplicates") {
		t.Errorf("GATK MarkDuplicates should follow minimap2 as it follows pbmm2:\n%s", got)
	}
}

func TestLongReadsWithoutMinimap2PresetStayOnPbmm2(t *testing.T) {
	_, log := fakeTools(t)
	dir := t.TempDir()
	task := longReadTask(t, dir, "SUBREAD")
	_ = processSample(task, writeRef(t, dir, 1000), "INFO", false, true, true, false, nil, runtimeOpts{threads: 2, gpu: testGPU(true)})
	got := calls(t, log)
	if strings.Contains(got, "pbrun minimap2") || !strings.Contains(got, "pbmm2 align") {
		t.Errorf("SUBREAD has no Parabricks preset and must use pbmm2:\n%s", got)
	}
}

func TestFq2BamDirectCram(t *testing.T) {
	for _, direct := range []bool{false, true} {
		t.Run(fmt.Sprintf("direct=%v", direct), func(t *testing.T) {
			_, log := fakeTools(t)
			dir := t.TempDir()
			ref := writeRef(t, dir, 1000)
			fwd, rev := filepath.Join(dir, "S1_1.fq.gz"), filepath.Join(dir, "S1_2.fq.gz")
			_ = os.WriteFile(fwd, []byte("x"), 0o644)
			_ = os.WriteFile(rev, []byte("x"), 0o644)
			bamDir := filepath.Join(dir, "S1", "bams")
			task := sampleTask{
				sample: "S1", bamDir: bamDir, fwd: fwd, rev: rev,
				aligner: "bwa-mem2", dupMarker: alignment.DupMarkerGatk,
				plan: []ProcessingReason{ReasonAlignFromReads, ReasonConvertRgmdBam, ReasonIndexRgmdCram},
			}
			pb := testGPU(true)
			pb.DirectCram = direct
			res := processSample(task, ref, "INFO", false, true, true, false, nil, runtimeOpts{threads: 2, gpu: pb, gpuAlign: true})
			if !res.success {
				t.Fatalf("processSample: %v", res.err)
			}
			cram := filepath.Join(bamDir, "S1.RGMD.cram")
			if _, err := os.Stat(cram); err != nil {
				t.Errorf("missing %s", cram)
			}
			got := calls(t, log)
			converted := strings.Contains(got, "samtools view") && strings.Contains(got, "-C")
			if direct && (converted || !strings.Contains(got, "--out-bam "+cram)) {
				t.Errorf("direct: fq2bam should write the cram and no conversion should run:\n%s", got)
			}
			if !direct && (!converted || !strings.Contains(got, "--out-bam "+filepath.Join(bamDir, "S1.RGMD.bam"))) {
				t.Errorf("default: fq2bam writes the bam and samtools converts it:\n%s", got)
			}
			if !strings.Contains(got, "samtools index") {
				t.Errorf("the cram must still be indexed:\n%s", got)
			}
		})
	}
}
