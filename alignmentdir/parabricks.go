package alignmentdir

// Parabricks (GPU) wiring for the data-directory pipeline.
//
// The plan, the file names and the cleanup are untouched: a step that runs on
// the GPU writes the same file the CPU step would. The only new decisions are
// whether this run may use the GPU at all (prepareGPU) and, per step, GPU
// first with the CPU as the fall back (onGPU).

import (
	"fmt"
	"os"
	"os/exec"
	"strings"

	"github.com/fatih/color"
	"github.com/gmaffy/genome-whisperer/alignment"
	"github.com/gmaffy/genome-whisperer/utils"
)

// gpuAligners are the --aligner values fq2bam stands in for. It is BWA-MEM;
// bowtie2 and pbmm2 have no GPU equivalent here and stay on the CPU.
func gpuAligner(aligner string) bool {
	return aligner == "bwa-mem" || aligner == "bwa-mem2"
}

// prepareGPU decides, once per run and before any sample starts, which steps
// may use the GPU. It returns an error only for --gpu on when the run cannot
// use it; with auto it narrows or disables the backend and says why.
//
// alignsOnGPU says whether any queued sample is about to be aligned from reads
// with a BWA aligner, which is when the BWA index is needed. It is built here,
// single-threaded, for the same reason EnsurePbmm2Index is.
func prepareGPU(opts *runtimeOpts, refFasta string, alignsOnGPU, verbose bool) error {
	if !opts.gpu.Active() {
		return nil
	}
	// The same ceiling that makes GATK read a bam instead of a cram. Whether
	// Parabricks can index or read past it is not documented, so these
	// references stay on the CPU until that is tested.
	if refExceedsBaiLimit(refFasta) {
		reason := fmt.Sprintf("the reference has contigs longer than %d bases, which Parabricks is not tested on", baiMaxPosition)
		if opts.gpu.MustUseGPU() {
			return fmt.Errorf("--gpu on, but %s", reason)
		}
		color.Yellow("Parabricks not used: %s. Running on the CPU.\n", reason)
		opts.gpu = nil
		return nil
	}

	if alignsOnGPU {
		if alignment.HasBwaIndex(refFasta) {
			opts.gpuAlign = true
		} else if _, err := exec.LookPath("bwa"); err == nil {
			color.Cyan("fq2bam needs a classic BWA index (bwa-mem2's is a different format); building it once ...\n")
			if iErr := utils.PrepareFastaFor(refFasta, []string{"bwa-mem"}, opts.threads, verbose); iErr != nil {
				if opts.gpu.MustUseGPU() {
					return fmt.Errorf("--gpu on, but building the BWA index for fq2bam failed: %w", iErr)
				}
				color.Yellow("Building the BWA index failed (%v); aligning on the CPU, BQSR on the GPU.\n", iErr)
			} else {
				opts.gpuAlign = true
			}
		} else {
			reason := "fq2bam needs a classic BWA index (" + refFasta + ".bwt etc.) and bwa is not installed to build it"
			if opts.gpu.MustUseGPU() {
				return fmt.Errorf("--gpu on, but %s", reason)
			}
			color.Yellow("%s; aligning on the CPU, BQSR on the GPU.\n", reason)
		}
	}

	color.Cyan("%s\n", opts.gpu.Summary())
	if alignsOnGPU {
		color.Cyan("GPU alignment (fq2bam): %v\n\n", opts.gpuAlign)
	}
	return nil
}

// onGPU runs gpu when there is one to run and the backend is on, falling back
// to cpu if it fails — unless --gpu on, where a GPU failure is the result. A
// nil gpu means the step has no GPU version here and goes straight to cpu.
func onGPU(opts runtimeOpts, sn, step string, gpu, cpu func() error) error {
	if gpu == nil || !opts.gpu.Active() {
		return cpu()
	}
	color.Cyan("[%s] %s on the GPU (Parabricks) ...\n", sn, step)
	err := gpu()
	if err == nil {
		return nil
	}
	if opts.gpu.MustUseGPU() {
		return fmt.Errorf("%s on the GPU: %w", step, err)
	}
	color.Yellow("[%s] %s failed on the GPU (%v); retrying on the CPU\n", sn, step, err)
	return cpu()
}

// runBQSRGPU is the GPU half of runBQSR: one recalibration table, applied.
//
// It skips the second BaseRecalibrator pass and AnalyzeCovariates, which only
// draw the before/after QC plot: recal_table2.txt and the plot PDF are not
// written on this route. The recalibrated bam and its CSI index are the same.
func runBQSRGPU(refFasta, input, output, recalTable string, knownSites []string, opts runtimeOpts, verbose bool) error {
	if err := alignment.PBBqsr(opts.gpu, refFasta, input, knownSites, recalTable, verbose); err != nil {
		return fmt.Errorf("pbrun bqsr: %w", err)
	}
	if err := alignment.PBApplyBqsr(opts.gpu, refFasta, input, recalTable, output, verbose); err != nil {
		return fmt.Errorf("pbrun applybqsr: %w", err)
	}
	// The CPU route writes no index from ApplyBQSR and builds a CSI here;
	// whatever applybqsr wrote is replaced so both routes leave the same files.
	if err := removeIfExists(indexCandidates(output)...); err != nil {
		return err
	}
	return alignment.BamIndex(output, opts.threads, verbose)
}

// gpuReadableBam returns the rgmd.bam when the GPU steps should read it rather
// than the cram: it is on disk with an index beside it. Parabricks documents
// its bqsr input as a BAM, so the bam is preferred wherever one survives.
func gpuReadableBam(rgmdBamPath string) string {
	if rgmdBamPath == "" {
		return ""
	}
	if info, err := os.Stat(rgmdBamPath); err != nil || info.Size() == 0 {
		return ""
	}
	for _, idx := range indexCandidates(rgmdBamPath) {
		if _, err := os.Stat(idx); err == nil {
			return rgmdBamPath
		}
	}
	return ""
}

// alignLongReadsGPU is alignLongReads on the GPU: Parabricks minimap2 to a
// partial name, renamed to sortedBam once complete, so an interrupted run never
// leaves a truncated file under the name the resume scan trusts.
func alignLongReadsGPU(pb *utils.Parabricks, se, refFasta, sortedBam, sample, mm2Preset string, verbose bool) error {
	partial := strings.TrimSuffix(sortedBam, ".bam") + ".partial.bam"
	if err := clearAlignment(sortedBam); err != nil {
		return err
	}
	if err := clearAlignment(partial); err != nil {
		return err
	}
	if err := alignment.PBMinimap2(pb, se, refFasta, partial, sample, pairedLibName(sample), mm2Preset, verbose); err != nil {
		_ = clearAlignment(partial)
		return err
	}
	// Parabricks may index the partial; the CPU route has no index here, and
	// MarkDuplicates does not need one.
	_ = removeIfExists(indexCandidates(partial)...)
	return os.Rename(partial, sortedBam)
}
