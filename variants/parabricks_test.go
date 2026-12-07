package variants

import (
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/gmaffy/genome-whisperer/utils"
)

func TestPBDeepVariantMode(t *testing.T) {
	cases := []struct {
		model, mode string
		extra       []string
		ok          bool
	}{
		{"", "shortread", nil, true},
		{"WGS", "shortread", nil, true},
		{"wes", "shortread", []string{"--use-wes-model"}, true},
		{"PACBIO", "pacbio", nil, true},
		{"ONT_R104", "ont", nil, true},
		{"HYBRID_PACBIO_ILLUMINA", "", nil, false},
	}
	for _, c := range cases {
		mode, extra, ok := pbDeepVariantMode(c.model)
		if mode != c.mode || ok != c.ok || !slices.Equal(extra, c.extra) {
			t.Errorf("pbDeepVariantMode(%q) = %q %v %v", c.model, mode, extra, ok)
		}
	}
}

func TestGpuIneligibleForLongContigs(t *testing.T) {
	if r := gpuIneligibleReason([]SeqInfo{{"Chr01", 300_000_000}}, []SeqInfo{{"ctg1", 1000}}); r != "" {
		t.Errorf("ordinary reference rejected: %s", r)
	}
	if r := gpuIneligibleReason([]SeqInfo{{"1A", 600_000_000}}, nil); !strings.Contains(r, "1A") {
		t.Errorf("a 600 Mb contig must keep the run on the CPU, got %q", r)
	}
}

func TestBuildPBArgs(t *testing.T) {
	hc := strings.Join(buildPBHaplotypeCallerArgs("/b/s1.cram", "/r/ref.fa", "/o/s1.tmp.g.vcf.gz", "/t",
		[]string{"--interval", "Chr01"}, true), " ")
	for _, want := range []string{"--ref /r/ref.fa", "--in-bam /b/s1.cram", "--out-variants /o/s1.tmp.g.vcf.gz",
		"--gvcf", "--tmp-dir /t", "--interval Chr01", "--htvc-low-memory"} {
		if !strings.Contains(hc, want) {
			t.Errorf("haplotypecaller args missing %q: %s", want, hc)
		}
	}
	dv := strings.Join(buildPBDeepVariantArgs("/b/s1.cram", "/r/ref.fa", "/o/x.g.vcf.gz", "/t", "/t/i.bed",
		"shortread", []string{"--use-wes-model"}), " ")
	for _, want := range []string{"--gvcf", "--mode shortread", "--interval-file /t/i.bed", "--use-wes-model"} {
		if !strings.Contains(dv, want) {
			t.Errorf("deepvariant args missing %q: %s", want, dv)
		}
	}
}

func TestGvcfBackendsOrder(t *testing.T) {
	j := gvcfJob{sample: SampleWork{Sample: "S1", Cram: "/b/S1.cram"}, chrom: "Chr01", seqs: []SeqInfo{{"Chr01", 100}}}
	labels := func(opts Options, caller, model string) []string {
		t.Helper()
		bs, err := gvcfBackends(opts, caller, j, "/o/S1.Chr01.g.vcf.gz", model, 4)
		if err != nil {
			t.Fatal(err)
		}
		var out []string
		for _, b := range bs {
			out = append(out, b.label)
		}
		return out
	}

	cpu := Options{}
	if got := labels(cpu, "gatk", "WGS"); !slices.Equal(got, []string{"GATK"}) {
		t.Errorf("no GPU, gatk: %v", got)
	}

	auto := Options{GPU: utils.NewParabricks("img", []utils.GPUInfo{{Index: 0}}, 1, false)}
	if got := labels(auto, "gatk", "WGS"); !slices.Equal(got, []string{"Parabricks HaplotypeCaller", "GATK"}) {
		t.Errorf("auto, gatk: %v", got)
	}
	if got := labels(auto, "deepvariant", "PACBIO"); !slices.Equal(got, []string{"Parabricks DeepVariant (pacbio)", "DeepVariant (PACBIO)"}) {
		t.Errorf("auto, deepvariant: %v", got)
	}
	if got := labels(auto, "deepvariant", "HYBRID_PACBIO_ILLUMINA"); !slices.Equal(got, []string{"DeepVariant (HYBRID_PACBIO_ILLUMINA)"}) {
		t.Errorf("auto, hybrid model must go to the CPU: %v", got)
	}

	on := Options{GPU: utils.NewParabricks("img", []utils.GPUInfo{{Index: 0}}, 1, false)}
	on.GPU.Required = true
	if got := labels(on, "gatk", "WGS"); !slices.Equal(got, []string{"Parabricks HaplotypeCaller"}) {
		t.Errorf("on, gatk must not fall back: %v", got)
	}
	if _, err := gvcfBackends(on, "deepvariant", j, "/o/x.g.vcf.gz", "HYBRID_PACBIO_ILLUMINA", 4); err == nil {
		t.Error("on with an unsupported DeepVariant model must be an error")
	}
}

// fakeDocker puts a docker on PATH that records its arguments and writes the
// files pbrun would: the --out-variants file and its .tbi, plus, for
// deepvariant, the plain VCF beside the gVCF.
func fakeDocker(t *testing.T, exitCode int) (argsFile string) {
	t.Helper()
	bin := t.TempDir()
	argsFile = filepath.Join(bin, "args")
	script := `#!/bin/sh
printf '%s\n' "$@" > "` + argsFile + `"
[ ` + map[bool]string{true: "1", false: "0"}[exitCode != 0] + ` = 1 ] && exit 1
out=""; tool=""; prev=""
for a in "$@"; do
  [ "$prev" = "pbrun" ] && tool="$a"
  [ "$prev" = "--out-variants" ] && out="$a"
  prev="$a"
done
echo gvcf > "$out"; echo idx > "$out.tbi"
if [ "$tool" = "deepvariant" ]; then v="${out%.g.vcf.gz}.vcf.gz"; echo vcf > "$v"; echo idx > "$v.tbi"; fi
`
	if err := os.WriteFile(filepath.Join(bin, "docker"), []byte(script), 0o755); err != nil {
		t.Fatal(err)
	}
	t.Setenv("PATH", bin+string(os.PathListSeparator)+os.Getenv("PATH"))
	t.Setenv("GENOME_WHISPERER_TMPDIR", t.TempDir())
	return argsFile
}

func TestCreateGvcfPBWritesTheCPUPaths(t *testing.T) {
	argsFile := fakeDocker(t, 0)
	dir := t.TempDir()
	bam := filepath.Join(dir, "S1.RGMD_bqsr.cram")
	ref := filepath.Join(dir, "ref.fa")
	final := filepath.Join(dir, "Chr01", "gatk_gvcfs", "S1.RGMD_bqsr.Chr01.g.vcf.gz")
	if err := os.MkdirAll(filepath.Dir(final), 0o755); err != nil {
		t.Fatal(err)
	}
	pb := utils.NewParabricks("img:1", []utils.GPUInfo{{Index: 3}}, 1, false)

	if _, err := CreateGvcfPBHaplotypeCaller(pb, bam, ref, []SeqInfo{{"Chr01", 1000}}, final, false); err != nil {
		t.Fatal(err)
	}
	for _, p := range []string{final, final + ".tbi"} {
		if _, err := os.Stat(p); err != nil {
			t.Errorf("missing %s", p)
		}
	}
	if _, err := os.Stat(tempGvcfPath(final)); err == nil {
		t.Error("temporary gVCF left behind")
	}
	raw, _ := os.ReadFile(argsFile)
	args := strings.Split(strings.TrimSpace(string(raw)), "\n")
	for _, want := range []string{`"device=3"`, "haplotypecaller", "--gvcf", "--num-gpus", "-v"} {
		if !slices.Contains(args, want) {
			t.Errorf("docker not called with %q: %v", want, args)
		}
	}

	// DeepVariant over a contig group keeps the plain VCF too, like the CPU path.
	dvFinal := filepath.Join(dir, "contigs", "dv_gvcfs", "S1.contigs.g.vcf.gz")
	if err := os.MkdirAll(filepath.Dir(dvFinal), 0o755); err != nil {
		t.Fatal(err)
	}
	if _, err := CreateGvcfPBDeepVariant(pb, bam, ref, []SeqInfo{{"c1", 10}, {"c2", 20}}, dvFinal, "shortread", nil, false); err != nil {
		t.Fatal(err)
	}
	for _, p := range []string{dvFinal, strings.TrimSuffix(dvFinal, ".g.vcf.gz") + ".vcf.gz"} {
		if _, err := os.Stat(p); err != nil {
			t.Errorf("missing %s", p)
		}
	}
}

func TestCreateGvcfPBFailureLeavesNothing(t *testing.T) {
	fakeDocker(t, 1)
	dir := t.TempDir()
	final := filepath.Join(dir, "S1.Chr01.g.vcf.gz")
	pb := utils.NewParabricks("img:1", []utils.GPUInfo{{Index: 0}}, 1, false)
	if _, err := CreateGvcfPBHaplotypeCaller(pb, filepath.Join(dir, "S1.cram"), filepath.Join(dir, "ref.fa"),
		[]SeqInfo{{"Chr01", 1000}}, final, false); err == nil {
		t.Fatal("expected the failed container to be reported")
	}
	entries, _ := os.ReadDir(dir)
	for _, e := range entries {
		if strings.Contains(e.Name(), ".vcf") {
			t.Errorf("left %s behind after a failure", e.Name())
		}
	}
}

// fakeWholeSampleTools puts a docker (pbrun) and a bcftools on PATH that
// record their calls and write the files they would. FAKE_DOCKER_FAIL=1 makes
// docker fail.
func fakeWholeSampleTools(t *testing.T) string {
	t.Helper()
	bin := t.TempDir()
	log := filepath.Join(bin, "calls.log")
	rec := `printf "%s %s\n" "$(basename "$0")" "$*" >> "` + log + `"`
	scripts := map[string]string{
		"docker": rec + `
[ "$FAKE_DOCKER_FAIL" = 1 ] && exit 1
tool=""; prev=""; out=""
for a in "$@"; do
  [ "$prev" = "pbrun" ] && tool="$a"
  [ "$prev" = "--out-variants" ] && out="$a"
  prev="$a"
done
echo gvcf > "$out"; echo idx > "$out.tbi"
if [ "$tool" = "deepvariant" ]; then v="${out%.g.vcf.gz}.vcf.gz"; echo vcf > "$v"; echo idx > "$v.tbi"; fi
exit 0`,
		"bcftools": rec + `
if [ "$1" = view ]; then
  prev=""; for a in "$@"; do [ "$prev" = "-o" ] && echo part > "$a"; prev="$a"; done
elif [ "$1" = index ]; then
  for a in "$@"; do last="$a"; done; echo idx > "$last.tbi"
fi
exit 0`,
	}
	for name, body := range scripts {
		if err := os.WriteFile(filepath.Join(bin, name), []byte("#!/bin/sh\n"+body+"\n"), 0o755); err != nil {
			t.Fatal(err)
		}
	}
	t.Setenv("PATH", bin+string(os.PathListSeparator)+os.Getenv("PATH"))
	t.Setenv("GENOME_WHISPERER_TMPDIR", t.TempDir())
	t.Setenv("FAKE_DOCKER_FAIL", "0")
	return log
}

// wholeSampleJobs is S1 with three chromosome groups and S2 with one.
func wholeSampleJobs(t *testing.T, opts Options) []gvcfJobResult {
	t.Helper()
	dir := t.TempDir()
	s1 := SampleWork{Sample: "S1", Cram: filepath.Join(dir, "S1.RGMD_bqsr.cram")}
	s2 := SampleWork{Sample: "S2", Cram: filepath.Join(dir, "S2.RGMD_bqsr.cram")}
	mk := func(s SampleWork, chrom string, seqs ...SeqInfo) gvcfJobResult {
		j := gvcfJob{sample: s, chrom: chrom, seqs: seqs}
		return gvcfJobResult{job: j, path: GvcfPath(opts, s, chrom)}
	}
	return []gvcfJobResult{
		mk(s1, "Chr01", SeqInfo{"Chr01", 1000}),
		mk(s1, "Chr02", SeqInfo{"Chr02", 2000}),
		mk(s1, "contigs", SeqInfo{"ctg1", 10}, SeqInfo{"ctg2", 20}),
		mk(s2, "Chr01", SeqInfo{"Chr01", 1000}),
	}
}

func TestGpuWholeSampleCallsSplitIntoPerChromFiles(t *testing.T) {
	log := fakeWholeSampleTools(t)
	opts := Options{OutDir: t.TempDir(), Caller: "gatk", RefFasta: "/g/ref.fa",
		GPU: utils.NewParabricks("img:1", []utils.GPUInfo{{Index: 0}}, 1, false)}
	jobs := wholeSampleJobs(t, opts)

	gvcfs, created, left := gpuWholeSampleCalls(opts, "gatk", jobs)
	if created != 3 || len(left) != 1 || left[0].job.sample.Sample != "S2" {
		t.Fatalf("created %d, left %v; want S1's 3 done and S2's single job left", created, left)
	}
	for _, r := range jobs[:3] {
		if _, err := os.Stat(r.path); err != nil {
			t.Errorf("missing %s", r.path)
		}
		if _, err := os.Stat(r.path + ".tbi"); err != nil {
			t.Errorf("missing index for %s", r.path)
		}
		if !slices.Contains(gvcfs[r.job.chrom], r.path) {
			t.Errorf("%s not reported for %s", r.path, r.job.chrom)
		}
	}
	raw, _ := os.ReadFile(log)
	calls := string(raw)
	if n := strings.Count(calls, "pbrun haplotypecaller"); n != 1 {
		t.Errorf("want one GPU call for S1, got %d:\n%s", n, calls)
	}
	if !strings.Contains(calls, "--interval-file") {
		t.Errorf("whole-sample call should cover all groups through a BED:\n%s", calls)
	}
	if !strings.Contains(calls, "-r Chr01") || !strings.Contains(calls, "-r Chr02") || !strings.Contains(calls, "-R ") {
		t.Errorf("split should use -r per chromosome and -R for the contig group:\n%s", calls)
	}
}

func TestGpuWholeSampleDeepVariantKeepsPlainVcf(t *testing.T) {
	fakeWholeSampleTools(t)
	opts := Options{OutDir: t.TempDir(), Caller: "deepvariant", RefFasta: "/g/ref.fa",
		GPU: utils.NewParabricks("img:1", []utils.GPUInfo{{Index: 0}}, 1, false)}
	jobs := wholeSampleJobs(t, opts)[:2]
	if _, created, left := gpuWholeSampleCalls(opts, "deepvariant", jobs); created != 2 || len(left) != 0 {
		t.Fatalf("created %d, left %d", created, len(left))
	}
	for _, r := range jobs {
		if _, err := os.Stat(plainVcfFor(r.path)); err != nil {
			t.Errorf("missing DeepVariant VCF %s", plainVcfFor(r.path))
		}
	}

	opts.ModelType = "HYBRID_PACBIO_ILLUMINA"
	if _, created, left := gpuWholeSampleCalls(opts, "deepvariant", jobs); created != 0 || len(left) != 2 {
		t.Errorf("an unsupported model must be left to the per-job loop: created %d left %d", created, len(left))
	}
}

func TestGpuWholeSampleFailureLeavesJobs(t *testing.T) {
	fakeWholeSampleTools(t)
	t.Setenv("FAKE_DOCKER_FAIL", "1")
	for _, required := range []bool{false, true} {
		pb := utils.NewParabricks("img:1", []utils.GPUInfo{{Index: 0}}, 1, false)
		pb.Required = required
		opts := Options{OutDir: t.TempDir(), Caller: "gatk", RefFasta: "/g/ref.fa", GPU: pb}
		jobs := wholeSampleJobs(t, opts)
		_, created, left := gpuWholeSampleCalls(opts, "gatk", jobs)
		if created != 0 || len(left) != len(jobs) {
			t.Errorf("required=%v: a failed call must leave every job for the per-job loop: created %d left %d",
				required, created, len(left))
		}
		for _, r := range jobs {
			if _, err := os.Stat(r.path); err == nil {
				t.Errorf("required=%v: %s written despite the failure", required, r.path)
			}
		}
	}
}
