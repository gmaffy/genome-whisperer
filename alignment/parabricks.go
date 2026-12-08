package alignment

// Parabricks (GPU) twins of the alignment-stage tools.
//
// Each function writes exactly the file its CPU counterpart writes, so the
// caller can swap one for the other without the rest of the pipeline noticing:
//
//	Fq2Bam              bwa(-mem2) mem | samtools sort  +  gatk MarkDuplicates
//	PBBqsr              gatk BaseRecalibrator
//	PBApplyBqsr         gatk ApplyBQSR
//	PBHaplotypeCaller   gatk HaplotypeCaller (plain VCF, for bootstrapping BQSR)
//
// Choosing between GPU and CPU, and falling back, is the caller's job.

import (
	"fmt"
	"log/slog"
	"os"
	"os/exec"
	"path/filepath"
	"strconv"
	"strings"
	"sync"

	"github.com/fatih/color"
	"github.com/gmaffy/genome-whisperer/utils"
)

// BwaIndexFiles are the classic BWA index files fq2bam reads beside the
// reference. A bwa-mem2 index is a different format and does not count.
func BwaIndexFiles(ref string) []string {
	var out []string
	for _, ext := range []string{".amb", ".ann", ".bwt", ".pac", ".sa"} {
		out = append(out, ref+ext)
	}
	return out
}

// HasBwaIndex reports whether every classic BWA index file is present.
func HasBwaIndex(ref string) bool {
	for _, f := range BwaIndexFiles(ref) {
		if info, err := os.Stat(f); err != nil || info.Size() == 0 {
			return false
		}
	}
	return true
}

// ReadGroup is the @RG line the CPU aligners use, written with literal \t
// escapes the way bwa -R and fq2bam --in-fq both expect. Kept in one place so
// CPU and GPU alignments of a sample carry identical read groups — the sample
// name in SM is what MergeGvcfs joins the cohort on.
func ReadGroup(sampleName, libName string) string {
	return fmt.Sprintf("@RG\\tID:%s.1\\tSM:%s\\tLB:%s\\tPL:BGISEQ\\tPU:%s.1", sampleName, sampleName, libName, sampleName)
}

// RgmdMetricsPath is the duplicate-metrics file beside an RGMD bam or cram:
// <sample>.RGMD.metrics.txt, the name gatk MarkDuplicates is given.
func RgmdMetricsPath(rgmdBam string) string {
	return strings.TrimSuffix(rgmdBam, filepath.Ext(rgmdBam)) + ".metrics.txt"
}

func lowMemArg(pb *utils.Parabricks, flag string) []string {
	if pb != nil && pb.LowMemory {
		return []string{flag}
	}
	return nil
}

// Fq2BamArgs is the pbrun fq2bam argument list. -M -Y match the CPU aligners.
func Fq2BamArgs(fwd, rev, ref, sampleName, libName, rgmdBam, tmpDir string, lowMem bool) []string {
	args := []string{
		"--ref", ref,
		"--in-fq", fwd, rev, ReadGroup(sampleName, libName),
		"--bwa-options=-M -Y",
		"--out-bam", rgmdBam,
		"--out-duplicate-metrics", RgmdMetricsPath(rgmdBam),
		"--tmp-dir", tmpDir,
	}
	if lowMem {
		args = append(args, "--low-memory")
	}
	return args
}

// Fq2Bam aligns a read pair, sorts and marks duplicates on the GPU, writing
// rgmdBam (and its metrics) directly. There is no sorted.bam on this route.
func Fq2Bam(pb *utils.Parabricks, fwd, rev, ref, sampleName, libName, rgmdBam string, verbose bool) error {
	clear := func() {
		for _, p := range []string{rgmdBam, rgmdBam + ".bai", rgmdBam + ".csi", rgmdBam + ".crai", RgmdMetricsPath(rgmdBam)} {
			_ = os.Remove(p)
		}
	}
	clear()
	// The sort spills on the order of the read set, so it goes where samtools
	// sort and MarkDuplicates spill, not to the small scratch.
	tmpDir := utils.SpillTmpDir(rgmdBam)
	args := Fq2BamArgs(fwd, rev, ref, sampleName, libName, rgmdBam, tmpDir, pb.LowMemory)
	mounts := utils.MountDirs(fwd, rev, ref, rgmdBam, filepath.Join(tmpDir, "x"))
	if err := pb.Run(verbose, tmpDir, mounts, "fq2bam", args...); err != nil {
		clear()
		return err
	}
	if info, err := os.Stat(rgmdBam); err != nil || info.Size() == 0 {
		clear()
		return fmt.Errorf("fq2bam finished but %s is missing or empty", rgmdBam)
	}
	return nil
}

// PBBqsrArgs is the pbrun bqsr argument list.
func PBBqsrArgs(ref, in string, knownSites []string, recalTable, tmpDir string) []string {
	args := []string{"--ref", ref, "--in-bam", in}
	for _, ks := range knownSites {
		args = append(args, "--knownSites", ks)
	}
	return append(args, "--out-recal-file", recalTable, "--tmp-dir", tmpDir)
}

// PBBqsr builds a recalibration table on the GPU.
func PBBqsr(pb *utils.Parabricks, ref, in string, knownSites []string, recalTable string, verbose bool) error {
	tmpDir := utils.WorkTmpDir(recalTable)
	args := PBBqsrArgs(ref, in, knownSites, recalTable, tmpDir)
	paths := append([]string{ref, in, recalTable, filepath.Join(tmpDir, "x")}, knownSites...)
	return pb.Run(verbose, tmpDir, utils.MountDirs(paths...), "bqsr", args...)
}

// PBApplyBqsrArgs is the pbrun applybqsr argument list.
func PBApplyBqsrArgs(ref, in, recalTable, out, tmpDir string) []string {
	return []string{"--ref", ref, "--in-bam", in, "--in-recal-file", recalTable, "--out-bam", out, "--tmp-dir", tmpDir}
}

// PBApplyBqsr writes the recalibrated bam on the GPU.
func PBApplyBqsr(pb *utils.Parabricks, ref, in, recalTable, out string, verbose bool) error {
	tmpDir := utils.SpillTmpDir(out)
	args := PBApplyBqsrArgs(ref, in, recalTable, out, tmpDir)
	mounts := utils.MountDirs(ref, in, recalTable, out, filepath.Join(tmpDir, "x"))
	return pb.Run(verbose, tmpDir, mounts, "applybqsr", args...)
}

// PBHaplotypeCallerArgs is the pbrun haplotypecaller argument list for a plain
// (not gVCF) whole-genome call.
func PBHaplotypeCallerArgs(ref, in, outVCF, tmpDir string, lowMem bool) []string {
	args := []string{"--ref", ref, "--in-bam", in, "--out-variants", outVCF, "--tmp-dir", tmpDir}
	if lowMem {
		args = append(args, "--htvc-low-memory")
	}
	return args
}

// PBHaplotypeCaller calls variants over the whole genome on the GPU. No
// interval scatter: the GPU tool covers the genome in one process.
func PBHaplotypeCaller(pb *utils.Parabricks, ref, in, outVCF string, verbose bool) error {
	tmpDir := utils.WorkTmpDir(outVCF)
	args := PBHaplotypeCallerArgs(ref, in, outVCF, tmpDir, pb.LowMemory)
	mounts := utils.MountDirs(ref, in, outVCF, filepath.Join(tmpDir, "x"))
	return pb.Run(verbose, tmpDir, mounts, "haplotypecaller", args...)
}

// ---------------------------------------------------------------------------
// Backend selection for the inline, --config and BQSR-command routes.
//
// Those routes are long functions with many callers (AlignReads, BQSR,
// GoBSAseq, GoPan), so the backend is set once per process with SetGPU rather
// than threaded through every signature. A process that never calls SetGPU
// runs on the CPU, exactly as before.
// ---------------------------------------------------------------------------

var (
	gpuMu      sync.Mutex
	gpuBackend *utils.Parabricks
	// gpuRefOK caches the per-reference decision, so a run warns about a
	// reference once rather than once per sample.
	gpuRefOK = map[string]bool{}
	// bwaIndexMu serialises building the BWA index: --config aligns samples in
	// parallel, and they must not race to write the same index files.
	bwaIndexMu sync.Mutex
)

// SetGPU sets the Parabricks backend for this package's routes. nil or a
// disabled backend means the CPU.
func SetGPU(pb *utils.Parabricks) {
	gpuMu.Lock()
	defer gpuMu.Unlock()
	gpuBackend = pb
	gpuRefOK = map[string]bool{}
}

// refHasLongContig reports whether the reference's .fai lists a contig past
// what a BAI/TBI index can address (2^29-1). An unreadable .fai reports false.
func refHasLongContig(ref string) bool {
	data, err := os.ReadFile(utils.FaiPath(ref))
	if err != nil {
		return false
	}
	for _, line := range strings.Split(string(data), "\n") {
		f := strings.Split(line, "\t")
		if len(f) < 2 {
			continue
		}
		if n, err := strconv.ParseInt(f[1], 10, 64); err == nil && n > 1<<29-1 {
			return true
		}
	}
	return false
}

// gpuForRef returns the backend to use for a step on this reference, or nil
// for the CPU. References with contigs past 512 Mb stay on the CPU (with --gpu
// on, that is an error), matching the data-directory route.
func gpuForRef(ref string) (*utils.Parabricks, error) {
	gpuMu.Lock()
	defer gpuMu.Unlock()
	pb := gpuBackend
	if !pb.Active() {
		return nil, nil
	}
	ok, seen := gpuRefOK[ref]
	if !seen {
		ok = !refHasLongContig(ref)
		gpuRefOK[ref] = ok
		if !ok && !pb.MustUseGPU() {
			color.Yellow("Parabricks not used for %s: it has contigs longer than 512 Mb, which Parabricks is not tested on.\n", filepath.Base(ref))
		}
	}
	if !ok {
		if pb.MustUseGPU() {
			return nil, fmt.Errorf("--gpu on, but %s has contigs longer than 512 Mb, which Parabricks is not tested on", ref)
		}
		return nil, nil
	}
	return pb, nil
}

// tryGPU runs a GPU step and reports whether it succeeded. A failure is an
// error only with --gpu on; with auto it is reported and the caller carries on
// with the CPU step.
func tryGPU(pb *utils.Parabricks, sample, step string, run func() error) (bool, error) {
	color.Cyan("[%s] %s on the GPU (Parabricks) ...\n", sample, step)
	err := run()
	if err == nil {
		return true, nil
	}
	if pb.MustUseGPU() {
		return false, fmt.Errorf("%s on the GPU: %w", step, err)
	}
	color.Yellow("[%s] %s failed on the GPU (%v); running it on the CPU\n", sample, step, err)
	return false, nil
}

// markCompleted writes a COMPLETED entry to the run log and to the in-memory
// copy the current function is consulting, so the CPU step that the GPU just
// did in its place is skipped now and on any resume.
func markCompleted(logged []utils.LogEntry, jlog *slog.Logger, section, prog, sample string) []utils.LogEntry {
	if jlog != nil {
		jlog.Info(section, "PROGRAM", prog, "SAMPLE", sample, "CHROMOSOME", "ALL", "STATUS", "COMPLETED")
	}
	return append(logged, utils.LogEntry{Program: prog, Sample: sample, Chromosome: "ALL", Status: "COMPLETED"})
}

// ensureBwaIndex makes sure fq2bam's classic BWA index exists, building it with
// bwa when it can. false means fq2bam cannot run.
func ensureBwaIndex(ref string, verbose bool) bool {
	bwaIndexMu.Lock()
	defer bwaIndexMu.Unlock()
	if HasBwaIndex(ref) {
		return true
	}
	if _, err := exec.LookPath("bwa"); err != nil {
		return false
	}
	color.Cyan("fq2bam needs a classic BWA index (bwa-mem2's is a different format); building it once ...\n")
	return utils.PrepareFastaFor(ref, []string{"bwa-mem"}, 1, verbose) == nil && HasBwaIndex(ref)
}

// fq2bamStage stands in for the BWA_MEM and MARK_DUPLICATES stages of
// RunAlignReads: on success it writes rgmdBam and marks both stages completed,
// so the CPU blocks that follow skip themselves. On any reason not to use the
// GPU it changes nothing and the CPU blocks run as before.
func fq2bamStage(ref, fwd, rev, sample, lib, rgmdBam string, logged []utils.LogEntry, jlog *slog.Logger, verbose bool) ([]utils.LogEntry, error) {
	if utils.StageHasCompleted(logged, "BWA_MEM", sample, "ALL") && utils.StageHasCompleted(logged, "MARK_DUPLICATES", sample, "ALL") {
		return logged, nil
	}
	pb, err := gpuForRef(ref)
	if err != nil || pb == nil {
		return logged, err
	}
	if !ensureBwaIndex(ref, verbose) {
		if pb.MustUseGPU() {
			return logged, fmt.Errorf("--gpu on, but fq2bam needs a classic BWA index for %s and bwa is not installed to build it", ref)
		}
		color.Yellow("[%s] No classic BWA index for fq2bam and no bwa to build one; aligning on the CPU\n", sample)
		return logged, nil
	}
	ok, err := tryGPU(pb, sample, "fq2bam (align + sort + MarkDuplicates)", func() error {
		return Fq2Bam(pb, fwd, rev, ref, sample, lib, rgmdBam, verbose)
	})
	if err != nil || !ok {
		return logged, err
	}
	logged = markCompleted(logged, jlog, "ALIGNMENT", "BWA_MEM", sample)
	logged = markCompleted(logged, jlog, "ALIGNMENT", "MARK_DUPLICATES", sample)
	return logged, nil
}

// bootstrapHaplotypeCallerOnGPU is the HaplotypeCaller stage of
// CreateKnownVariants on the GPU: one whole-genome call to rawVCF, indexed for
// the SelectVariants steps that read it next. done is false when the CPU
// should run the stage instead.
func bootstrapHaplotypeCallerOnGPU(ref, bam, rawVCF string, verbose bool) (done bool, err error) {
	pb, err := gpuForRef(ref)
	if err != nil || pb == nil {
		return false, err
	}
	return tryGPU(pb, filepath.Base(bam), "HaplotypeCaller (bootstrap)", func() error {
		if err := PBHaplotypeCaller(pb, ref, bam, rawVCF, verbose); err != nil {
			_ = os.Remove(rawVCF)
			_ = os.Remove(rawVCF + ".tbi")
			return err
		}
		if _, err := os.Stat(rawVCF + ".tbi"); err == nil {
			return nil
		}
		return utils.RunExec(verbose, "gatk", "IndexFeatureFile", "-I", rawVCF)
	})
}

// Minimap2Preset maps a pbmm2 --preset to the Parabricks minimap2 preset that
// stands in for it. ok is false where Parabricks has none, and those samples
// stay on pbmm2:
//
//	HIFI, CCS  → map-pbmm2  (Parabricks' preset built from pbmm2's own defaults)
//	ISOSEQ     → splice:hq  (final PacBio Iso-Seq / cDNA)
//	SUBREAD, UNROLLED       no equivalent
func Minimap2Preset(pbmm2Preset string) (string, bool) {
	switch strings.ToUpper(strings.TrimSpace(pbmm2Preset)) {
	case "HIFI", "CCS":
		return "map-pbmm2", true
	case "ISOSEQ":
		return "splice:hq", true
	default:
		return "", false
	}
}

// PBMinimap2Args is the pbrun minimap2 argument list for one long-read FASTQ.
// The read group is given through the --read-group-* flags, which is how the
// Parabricks docs describe it for minimap2. SM, LB and PL match pbmm2AlignCmd;
// the ID is built by Parabricks from the prefix and may be spelled differently
// from pbmm2's "<sample>.1".
func PBMinimap2Args(se, ref, outBam, sampleName, libName, preset, tmpDir string, lowMem bool) []string {
	args := []string{
		"--ref", ref,
		"--in-fq", se,
		"--out-bam", outBam,
		"--preset", preset,
		"--read-group-sm", sampleName,
		"--read-group-lb", libName,
		"--read-group-pl", "PACBIO",
		"--read-group-id-prefix", sampleName,
		"--tmp-dir", tmpDir,
	}
	if lowMem {
		args = append(args, "--low-memory")
	}
	return args
}

// PBMinimap2 aligns a long-read FASTQ on the GPU into a coordinate-sorted BAM,
// the file Pbmm2Align writes. Duplicate marking is left to the caller, as it
// is after pbmm2.
func PBMinimap2(pb *utils.Parabricks, se, ref, outBam, sampleName, libName, preset string, verbose bool) error {
	tmpDir := utils.SpillTmpDir(outBam)
	args := PBMinimap2Args(se, ref, outBam, sampleName, libName, preset, tmpDir, pb.LowMemory)
	mounts := utils.MountDirs(se, ref, outBam, filepath.Join(tmpDir, "x"))
	if err := pb.Run(verbose, tmpDir, mounts, "minimap2", args...); err != nil {
		return err
	}
	if info, err := os.Stat(outBam); err != nil || info.Size() == 0 {
		return fmt.Errorf("minimap2 finished but %s is missing or empty", outBam)
	}
	return nil
}
