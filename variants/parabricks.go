package variants

// Parabricks (GPU) gVCF calling.
//
// These are the GPU twins of createGvcfGATKWithResources and CreateGvcfDV. They
// take the same inputs and write the same file at the same path — the one
// GvcfPath names — through the same temp-then-rename commit, so discovery,
// resume and MergeGvcfs treat a GPU gVCF exactly like a CPU one.

import (
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"sync"

	"github.com/fatih/color"
	"github.com/gmaffy/genome-whisperer/utils"
)

// baiMaxPosition is the highest coordinate a BAI/TBI index can address.
// Parabricks does not document whether it reads or writes CSI indexes, so a
// reference with a longer contig stays on the CPU until that is tested.
const baiMaxPosition = 1<<29 - 1

// pbDeepVariantMode maps --model-type to the Parabricks deepvariant --mode and
// any extra flag. ok is false for a model Parabricks has no mode for, which is
// then called on the CPU.
func pbDeepVariantMode(modelType string) (mode string, extra []string, ok bool) {
	switch strings.ToUpper(strings.TrimSpace(modelType)) {
	case "", "WGS":
		return "shortread", nil, true
	case "WES":
		return "shortread", []string{"--use-wes-model"}, true
	case "PACBIO":
		return "pacbio", nil, true
	case "ONT_R104", "ONT":
		return "ont", nil, true
	default: // HYBRID_PACBIO_ILLUMINA and anything unknown
		return "", nil, false
	}
}

// gpuIneligibleReason says why a whole run cannot use the GPU, or "" if it can.
func gpuIneligibleReason(chroms, contigs []SeqInfo) string {
	for _, list := range [][]SeqInfo{chroms, contigs} {
		for _, s := range list {
			if s.Len > baiMaxPosition {
				return fmt.Sprintf("contig %s is %d bp, longer than a BAI/TBI index can address; "+
					"Parabricks support for such references is untested", s.ID, s.Len)
			}
		}
	}
	return ""
}

// writeRegionsBed writes a BED covering whole sequences into dir and returns
// its path. Parabricks deepvariant takes intervals as BED only.
func writeRegionsBed(dir, prefix string, seqs []SeqInfo) (string, error) {
	f, err := os.CreateTemp(dir, prefix+"_*.bed")
	if err != nil {
		return "", fmt.Errorf("creating interval BED: %w", err)
	}
	for _, s := range seqs {
		if _, wErr := fmt.Fprintf(f, "%s\t0\t%d\n", s.ID, s.Len); wErr != nil {
			f.Close()
			os.Remove(f.Name())
			return "", fmt.Errorf("writing interval BED: %w", wErr)
		}
	}
	if cErr := f.Close(); cErr != nil {
		os.Remove(f.Name())
		return "", fmt.Errorf("closing interval BED: %w", cErr)
	}
	return f.Name(), nil
}

// ensureVcfIndex makes sure a bgzipped VCF Parabricks wrote has the index the
// rest of the pipeline validates against.
func ensureVcfIndex(vcf string, verbose bool) error {
	for _, ext := range []string{".tbi", ".csi"} {
		if _, err := os.Stat(vcf + ext); err == nil {
			return nil
		}
	}
	return utils.RunExec(verbose, "bcftools", "index", "--tbi", "--force", vcf)
}

// buildPBHaplotypeCallerArgs is the pbrun haplotypecaller argument list, split
// out so it can be tested without a GPU.
func buildPBHaplotypeCallerArgs(bam, refFile, outGVCF, tmpDir string, regionArgs []string, lowMem bool) []string {
	args := []string{
		"--ref", refFile,
		"--in-bam", bam,
		"--out-variants", outGVCF,
		"--gvcf",
		"--tmp-dir", tmpDir,
	}
	args = append(args, regionArgs...)
	if lowMem {
		args = append(args, "--htvc-low-memory")
	}
	return args
}

// buildPBDeepVariantArgs is the pbrun deepvariant argument list.
func buildPBDeepVariantArgs(bam, refFile, outGVCF, tmpDir, bed, mode string, extra []string) []string {
	args := []string{
		"--ref", refFile,
		"--in-bam", bam,
		"--out-variants", outGVCF,
		"--gvcf",
		"--mode", mode,
		"--interval-file", bed,
		"--tmp-dir", tmpDir,
	}
	return append(args, extra...)
}

// CreateGvcfPBHaplotypeCaller is createGvcfGATKWithResources on the GPU.
func CreateGvcfPBHaplotypeCaller(pb *utils.Parabricks, bam, refFile string, chroms []SeqInfo, theGVCF string, verbose bool) (string, error) {
	tmpDir := utils.WorkTmpDir(theGVCF)

	var regionArgs []string
	if len(chroms) == 1 {
		regionArgs = []string{"--interval", chroms[0].ID}
	} else {
		bed, err := writeRegionsBed(tmpDir, "pb_htvc_intervals", chroms)
		if err != nil {
			return "", err
		}
		defer os.Remove(bed)
		regionArgs = []string{"--interval-file", bed}
	}

	tmpGVCF := tempGvcfPath(theGVCF)
	cleanupVcfTemp(tmpGVCF)

	args := buildPBHaplotypeCallerArgs(bam, refFile, tmpGVCF, tmpDir, regionArgs, pb.LowMemory)
	mounts := utils.MountDirs(bam, refFile, theGVCF, filepath.Join(tmpDir, "x"))
	if err := pb.Run(verbose, tmpDir, mounts, "haplotypecaller", args...); err != nil {
		cleanupVcfTemp(tmpGVCF)
		return "", err
	}
	if err := ensureVcfIndex(tmpGVCF, verbose); err != nil {
		cleanupVcfTemp(tmpGVCF)
		return "", fmt.Errorf("indexing %s: %w", tmpGVCF, err)
	}
	if err := commitVcfOutput(tmpGVCF, theGVCF); err != nil {
		cleanupVcfTemp(tmpGVCF)
		return "", err
	}
	return theGVCF, nil
}

// CreateGvcfPBDeepVariant is CreateGvcfDV on the GPU. Like the CPU version it
// also keeps the per-sample VCF that deepvariant writes beside the gVCF.
func CreateGvcfPBDeepVariant(pb *utils.Parabricks, bam, refFile string, chroms []SeqInfo, theGVCF, mode string, extra []string, verbose bool) (string, error) {
	tmpDir := utils.WorkTmpDir(theGVCF)
	bed, err := writeRegionsBed(tmpDir, "pb_dv_intervals", chroms)
	if err != nil {
		return "", err
	}
	defer os.Remove(bed)

	tmpGVCF := tempGvcfPath(theGVCF)
	vcfPath := strings.TrimSuffix(theGVCF, ".g.vcf.gz") + ".vcf.gz"
	// With --gvcf, deepvariant also writes a plain VCF named after the gVCF.
	tmpVCF := strings.TrimSuffix(tmpGVCF, ".g.vcf.gz") + ".vcf.gz"
	cleanupVcfTemp(tmpGVCF)
	cleanupVcfTemp(tmpVCF)

	args := buildPBDeepVariantArgs(bam, refFile, tmpGVCF, tmpDir, bed, mode, extra)
	mounts := utils.MountDirs(bam, refFile, theGVCF, bed)
	if err := pb.Run(verbose, tmpDir, mounts, "deepvariant", args...); err != nil {
		cleanupVcfTemp(tmpGVCF)
		cleanupVcfTemp(tmpVCF)
		return "", err
	}
	if err := ensureVcfIndex(tmpGVCF, verbose); err != nil {
		cleanupVcfTemp(tmpGVCF)
		cleanupVcfTemp(tmpVCF)
		return "", fmt.Errorf("indexing %s: %w", tmpGVCF, err)
	}
	if _, sErr := os.Stat(tmpVCF); sErr == nil {
		if iErr := ensureVcfIndex(tmpVCF, verbose); iErr != nil {
			color.Yellow("indexing %s: %v\n", tmpVCF, iErr)
		}
		if err := commitVcfOutput(tmpVCF, vcfPath); err != nil {
			cleanupVcfTemp(tmpGVCF)
			cleanupVcfTemp(tmpVCF)
			return "", err
		}
	}
	if err := commitVcfOutput(tmpGVCF, theGVCF); err != nil {
		cleanupVcfTemp(tmpGVCF)
		return "", err
	}
	return theGVCF, nil
}

// gvcfBackend is the function that will call one gVCF job, and its label.
type gvcfBackend struct {
	label string
	gpu   bool
	run   func() error
}

// gvcfBackends returns the backends to try for one job, in order: the GPU one
// first when it applies, then the CPU one as the fall back. With --gpu on the
// CPU fall back is left out, so a GPU failure fails the job.
func gvcfBackends(opts Options, caller string, j gvcfJob, theGVCF, modelType string, gatkHeapGB int) ([]gvcfBackend, error) {
	cpuGATK := gvcfBackend{"GATK", false, func() error {
		_, err := createGvcfGATKWithResources(j.sample.Cram, opts.RefFasta, j.seqs, theGVCF, opts.GatkLogLevel, opts.Verbose, opts.Threads, gatkHeapGB)
		return err
	}}
	cpuDV := gvcfBackend{"DeepVariant (" + modelType + ")", false, func() error {
		_, err := CreateGvcfDV(j.sample.Cram, opts.RefFasta, j.seqs, theGVCF, opts.DVVer, modelType, opts.Verbose, opts.Threads)
		return err
	}}

	pb := opts.GPU
	if !pb.Active() {
		if caller == "gatk" {
			return []gvcfBackend{cpuGATK}, nil
		}
		return []gvcfBackend{cpuDV}, nil
	}

	var gpu gvcfBackend
	cpu := cpuGATK
	if caller == "gatk" {
		gpu = gvcfBackend{"Parabricks HaplotypeCaller", true, func() error {
			_, err := CreateGvcfPBHaplotypeCaller(pb, j.sample.Cram, opts.RefFasta, j.seqs, theGVCF, opts.Verbose)
			return err
		}}
	} else {
		cpu = cpuDV
		mode, extra, ok := pbDeepVariantMode(modelType)
		if !ok {
			if pb.MustUseGPU() {
				return nil, fmt.Errorf("--gpu on, but Parabricks has no DeepVariant mode for model %s", modelType)
			}
			return []gvcfBackend{cpuDV}, nil
		}
		gpu = gvcfBackend{"Parabricks DeepVariant (" + mode + ")", true, func() error {
			_, err := CreateGvcfPBDeepVariant(pb, j.sample.Cram, opts.RefFasta, j.seqs, theGVCF, mode, extra, opts.Verbose)
			return err
		}}
	}
	if pb.MustUseGPU() {
		return []gvcfBackend{gpu}, nil
	}
	return []gvcfBackend{gpu, cpu}, nil
}

// ---------------------------------------------------------------------------
// One GPU call per sample.
//
// The CPU route calls each chromosome as its own job, which is how it spreads
// a sample over many cores. On the GPU that costs the tool's start-up — loading
// the reference and models onto the card — once per chromosome. Here a
// sample's remaining jobs are called together over one BED and the result is
// split back into exactly the per-chromosome files the jobs would have
// written, so discovery, resume and MergeGvcfs see no difference.
// ---------------------------------------------------------------------------

// splitVcf writes the records of whole that fall on seqs to final, indexed,
// through the usual temp-then-rename commit.
func splitVcf(whole string, seqs []SeqInfo, final string, verbose bool) error {
	if err := os.MkdirAll(filepath.Dir(final), 0o755); err != nil {
		return err
	}
	tmp := tempGvcfPath(final)
	cleanupVcfTemp(tmp)

	args := []string{"view", "-Oz", "-o", tmp}
	if len(seqs) == 1 {
		args = append(args, "-r", seqs[0].ID)
	} else {
		bed, err := writeRegionsBed(utils.WorkTmpDir(final), "split_regions", seqs)
		if err != nil {
			return err
		}
		defer os.Remove(bed)
		args = append(args, "-R", bed)
	}
	args = append(args, whole)
	if err := utils.RunExec(verbose, "bcftools", args...); err != nil {
		cleanupVcfTemp(tmp)
		return fmt.Errorf("splitting %s: %w", filepath.Base(final), err)
	}
	if err := utils.RunExec(verbose, "bcftools", "index", "--tbi", "--force", tmp); err != nil {
		cleanupVcfTemp(tmp)
		return fmt.Errorf("indexing %s: %w", tmp, err)
	}
	if err := commitVcfOutput(tmp, final); err != nil {
		cleanupVcfTemp(tmp)
		return err
	}
	return nil
}

// plainVcfFor is the per-sample VCF DeepVariant writes beside a gVCF.
func plainVcfFor(gvcf string) string {
	return strings.TrimSuffix(gvcf, ".g.vcf.gz") + ".vcf.gz"
}

// gpuWholeSample calls one sample's jobs in a single GPU process and splits the
// result. It returns the jobs it finished and the ones it did not; with --gpu
// on, a failed whole-sample call is returned as an error instead.
func gpuWholeSample(opts Options, caller string, jobs []gvcfJobResult) (done, left []gvcfJobResult, err error) {
	sample := jobs[0].job.sample
	var seqs []SeqInfo
	for _, r := range jobs {
		seqs = append(seqs, r.job.seqs...)
	}

	workDir := filepath.Join(utils.WorkTmpDir(jobs[0].path), "pb_whole_"+sample.Sample)
	if err := os.MkdirAll(workDir, 0o755); err != nil {
		return nil, jobs, nil
	}
	defer os.RemoveAll(workDir)
	whole := filepath.Join(workDir, sample.Sample+".all.g.vcf.gz")

	pb := opts.GPU
	var callErr error
	if caller == "gatk" {
		_, callErr = CreateGvcfPBHaplotypeCaller(pb, sample.Cram, opts.RefFasta, seqs, whole, opts.Verbose)
	} else {
		mode, extra, _ := pbDeepVariantMode(modelTypeFor(opts, sample))
		_, callErr = CreateGvcfPBDeepVariant(pb, sample.Cram, opts.RefFasta, seqs, whole, mode, extra, opts.Verbose)
	}
	if callErr != nil {
		if pb.MustUseGPU() {
			return nil, jobs, fmt.Errorf("[%s] whole-sample GPU call: %w", sample.label(), callErr)
		}
		color.Yellow("[%s] whole-sample GPU call failed (%v); calling its %d chromosome group(s) one at a time\n",
			sample.label(), callErr, len(jobs))
		return nil, jobs, nil
	}

	_, plainErr := os.Stat(plainVcfFor(whole))
	for _, r := range jobs {
		sErr := splitVcf(whole, r.job.seqs, r.path, opts.Verbose)
		if sErr == nil && caller != "gatk" && plainErr == nil {
			// Kept like the CPU route keeps it; not one the pipeline reads, so
			// a failure here is reported and does not fail the job.
			if pErr := splitVcf(plainVcfFor(whole), r.job.seqs, plainVcfFor(r.path), opts.Verbose); pErr != nil {
				color.Yellow("[%s] %s: %v\n", sample.label(), r.job.chrom, pErr)
			}
		}
		if sErr != nil {
			color.Yellow("[%s] %s: %v; it will be called on its own\n", sample.label(), r.job.chrom, sErr)
			left = append(left, r)
			continue
		}
		done = append(done, r)
	}
	return done, left, nil
}

// gpuWholeSampleCalls runs gpuWholeSample for every sample with two or more
// jobs left, as many samples at once as there are GPU groups. A sample with a
// single job, or a DeepVariant model Parabricks has no mode for, is left to the
// per-job loop, which handles both already.
func gpuWholeSampleCalls(opts Options, caller string, remaining []gvcfJobResult) (gvcfs map[string][]string, created int, left []gvcfJobResult) {
	gvcfs = map[string][]string{}
	bySample := map[string][]gvcfJobResult{}
	var order []string
	for _, r := range remaining {
		key := r.job.sample.Sample
		if _, seen := bySample[key]; !seen {
			order = append(order, key)
		}
		bySample[key] = append(bySample[key], r)
	}

	var batches [][]gvcfJobResult
	for _, key := range order {
		jobs := bySample[key]
		if caller != "gatk" {
			if _, _, ok := pbDeepVariantMode(modelTypeFor(opts, jobs[0].job.sample)); !ok {
				left = append(left, jobs...)
				continue
			}
		}
		if len(jobs) < 2 {
			left = append(left, jobs...)
			continue
		}
		batches = append(batches, jobs)
	}
	if len(batches) == 0 {
		return gvcfs, 0, left
	}

	color.Cyan("GPU: calling %d sample(s) in one Parabricks process each, then splitting by chromosome\n\n", len(batches))

	var (
		mu  sync.Mutex
		wg  sync.WaitGroup
		sem = make(chan struct{}, max(opts.GPU.Concurrency(), 1))
	)
	for _, jobs := range batches {
		wg.Add(1)
		go func(jobs []gvcfJobResult) {
			defer wg.Done()
			sem <- struct{}{}
			defer func() { <-sem }()
			done, notDone, err := gpuWholeSample(opts, caller, jobs)
			mu.Lock()
			defer mu.Unlock()
			if err != nil {
				// --gpu on: leave the jobs to the per-job loop, which also uses
				// only the GPU and records each failure against its chromosome.
				color.Red("%v\n", err)
			}
			for _, r := range done {
				gvcfs[r.job.chrom] = append(gvcfs[r.job.chrom], r.path)
				created++
				utils.Printf("[%s] %s gvcf done (GPU, whole-sample)\n", r.job.sample.label(), r.job.chrom)
			}
			left = append(left, notDone...)
		}(jobs)
	}
	wg.Wait()
	return gvcfs, created, left
}
