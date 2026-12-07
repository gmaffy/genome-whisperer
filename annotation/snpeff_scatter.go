package annotation

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"sync"

	"github.com/gmaffy/genome-whisperer/utils"
)

// SnpEffOptions configures Stage 3 snpEff execution and table extraction.
type SnpEffOptions struct {
	BSAseq          bool
	Verbose         bool
	SkipVerify      bool // skip quick BGZF/header validation when checking reusable outputs
	NoStats         bool // pass -noStats (skips HTML summary computation)
	Canonical       bool // pass -canon (report canonical transcripts only)
	UpDownStreamLen int  // >0 passes -ud <N>; 0 uses SnpEff's default (5000 bp)
	Threads         int  // >1 enables parallel per-chromosome scatter-gather on indexed BGZF VCFs
	HeapGB          int  // >0 overrides RAM-based default JVM heap size
}

const (
	snpEffMinScatterMemPerWorkerGB = 4
	snpEffStderrCapBytes           = 64 << 10
)

func clampInt(v, lo, hi int) int {
	if v < lo {
		return lo
	}
	if v > hi {
		return hi
	}
	return v
}

// snpEffDefaultHeapGB sizes each snpEff JVM heap from available system RAM and
// worker concurrency, replacing the fixed 4 GB ceiling so large eukaryotic or
// polyploid predictors avoid GC thrashing while concurrent shards stay within RAM.
func snpEffDefaultHeapGB(availMemGB, workers int) int {
	if workers < 1 {
		workers = 1
	}
	if availMemGB <= 0 {
		return 4
	}
	if workers == 1 {
		return clampInt(availMemGB/2, 4, 16)
	}
	return clampInt((availMemGB*3/4)/workers, 2, 12)
}

// maxScatterWorkers determines how many snpEff JVMs can run side by side without
// oversubscribing CPU cores or free RAM.
func maxScatterWorkers(opts SnpEffOptions, availMemGB int) int {
	w := opts.Threads
	if w <= 1 {
		return 1
	}
	if cpus := runtime.NumCPU(); w > cpus {
		w = cpus
	}
	minPerWorker := snpEffMinScatterMemPerWorkerGB
	if opts.HeapGB > 0 {
		minPerWorker = opts.HeapGB + 1
	}
	if availMemGB > 0 {
		byMem := availMemGB / minPerWorker
		if byMem < 1 {
			byMem = 1
		}
		if w > byMem {
			w = byMem
		}
	}
	return w
}

type contigCount struct {
	name    string
	records int64
}

// listIndexedContigs queries bcftools index -s (falling back to tabix -l when
// counts are absent, e.g. GATK-written .tbi indexes) on an indexed .vcf.gz and
// returns populated contigs in exact VCF/index order.
func listIndexedContigs(vcf string) ([]contigCount, error) {
	if !strings.HasSuffix(strings.ToLower(vcf), ".vcf.gz") {
		return nil, nil
	}
	if !hasVcfIndex(vcf) {
		return nil, nil
	}
	if _, err := exec.LookPath("bcftools"); err != nil {
		return nil, nil
	}
	if out, err := exec.Command("bcftools", "index", "-s", vcf).Output(); err == nil {
		var withCounts, allListed []contigCount
		for _, line := range strings.Split(strings.TrimSpace(string(out)), "\n") {
			if line == "" {
				continue
			}
			fields := strings.Split(line, "\t")
			if len(fields) < 1 || fields[0] == "" {
				continue
			}
			allListed = append(allListed, contigCount{name: fields[0], records: 1})
			if len(fields) >= 3 {
				if n, pErr := strconv.ParseInt(strings.TrimSpace(fields[2]), 10, 64); pErr == nil && n > 0 {
					withCounts = append(withCounts, contigCount{name: fields[0], records: n})
				}
			}
		}
		if len(withCounts) > 0 {
			return withCounts, nil
		}
		if len(allListed) > 0 {
			return allListed, nil
		}
	}
	// Fallback for indexes without pseudo-bin counts: tabix -l lists only
	// contigs that have indexed records, in index order.
	if _, err := exec.LookPath("tabix"); err == nil {
		if out, err := exec.Command("tabix", "-l", vcf).Output(); err == nil {
			var contigs []contigCount
			for _, line := range strings.Split(strings.TrimSpace(string(out)), "\n") {
				if line != "" {
					contigs = append(contigs, contigCount{name: line, records: 1})
				}
			}
			return contigs, nil
		}
	}
	return nil, nil
}

// planContigShards partitions an ordered list of populated contigs into at most
// maxWorkers contiguous shards with balanced record counts. Contiguous slices
// guarantee every shard's VCF stays in exact reference-dictionary order so
// bcftools concat --naive can stitch them with zero decompression/recompression.
func planContigShards(contigs []contigCount, maxWorkers int) [][]string {
	if maxWorkers <= 1 || len(contigs) < 2 {
		return nil
	}
	k := maxWorkers
	if k > len(contigs) {
		k = len(contigs)
	}

	var total int64
	for _, c := range contigs {
		total += c.records
	}

	shards := make([][]string, 0, k)
	var cur []string
	var curRecs int64
	var remaining = total

	for i, c := range contigs {
		cur = append(cur, c.name)
		curRecs += c.records
		remaining -= c.records

		shardsLeft := k - len(shards) - 1
		contigsLeft := len(contigs) - i - 1
		if shardsLeft == 0 {
			continue
		}
		target := (curRecs + remaining) / int64(shardsLeft+1)
		if target < 1 {
			target = 1
		}
		// Flush shard once we reach the target weight or must leave at least
		// one contig for each remaining shard.
		if curRecs >= target || contigsLeft == shardsLeft {
			shards = append(shards, cur)
			cur = nil
			curRecs = 0
		}
	}
	if len(cur) > 0 {
		shards = append(shards, cur)
	}
	if len(shards) < 2 {
		return nil
	}
	return shards
}

func hasVcfIndex(vcf string) bool {
	for _, ext := range []string{".tbi", ".csi"} {
		if _, err := os.Stat(vcf + ext); err == nil {
			return true
		}
	}
	return false
}

func indexVcfGzStrict(vcfGz string, verbose bool) error {
	var lastErr error
	if _, err := exec.LookPath("bcftools"); err == nil {
		if err := utils.RunExec(verbose, "bcftools", "index", "--tbi", "--force", vcfGz); err == nil {
			return nil
		} else {
			lastErr = err
			_ = os.Remove(vcfGz + ".tbi")
		}
		if err := utils.RunExec(verbose, "bcftools", "index", "--csi", "--force", vcfGz); err == nil {
			return nil
		} else {
			lastErr = err
			_ = os.Remove(vcfGz + ".csi")
		}
	}
	if _, err := exec.LookPath("tabix"); err == nil {
		if err := utils.RunExec(verbose, "tabix", "-f", "-p", "vcf", vcfGz); err == nil {
			return nil
		} else {
			lastErr = err
			_ = os.Remove(vcfGz + ".tbi")
		}
		if err := utils.RunExec(verbose, "tabix", "-f", "-C", "-p", "vcf", vcfGz); err == nil {
			return nil
		} else {
			lastErr = err
			_ = os.Remove(vcfGz + ".csi")
		}
	}
	if lastErr != nil {
		return lastErr
	}
	return fmt.Errorf("neither bcftools nor tabix found on PATH to index %s", vcfGz)
}

// runSnpEffShard streams a single contiguous region slice through:
//
//	bcftools view -O v -r <regions> <vcf> | snpEff -noStats -noLog ... <db> -
//
// and into utils.StreamVCFToBGZFAndTable, producing shardVcfGz and shardTsv.
func runSnpEffShard(vcf, db, configPath string, regions []string, shardVcfGz, shardTsv string, omitTsvHeader bool, heapGB int, opts SnpEffOptions) error {
	shardOpts := opts
	shardOpts.NoStats = true

	args := buildSnpEffArgs(configPath, "", db, "-", shardOpts)

	pr, pw, err := os.Pipe()
	if err != nil {
		return fmt.Errorf("creating shard pipe: %w", err)
	}

	bcfCmd := exec.Command("bcftools", "view", "-O", "v", "-r", strings.Join(regions, ","), vcf)
	bcfCmd.Stdout = pw
	bcfStderr := utils.NewLimitedBuffer(snpEffStderrCapBytes)
	if opts.Verbose {
		bcfLog := utils.LogWriter()
		defer bcfLog.Close()
		bcfCmd.Stderr = io.MultiWriter(bcfLog, bcfStderr)
	} else {
		bcfCmd.Stderr = bcfStderr
	}

	snpCmd := exec.Command("snpEff", args...)
	snpCmd.Env = snpEffEnvWithDefaultHeap(os.Environ(), heapGB)
	snpCmd.Stdin = pr
	snpStderr := utils.NewLimitedBuffer(snpEffStderrCapBytes)
	if opts.Verbose {
		snpLog := utils.LogWriter()
		defer snpLog.Close()
		snpCmd.Stderr = io.MultiWriter(snpLog, snpStderr)
	} else {
		snpCmd.Stderr = snpStderr
	}

	snpStdout, err := snpCmd.StdoutPipe()
	if err != nil {
		pr.Close()
		pw.Close()
		return fmt.Errorf("creating snpEff stdout pipe: %w", err)
	}

	if err := bcfCmd.Start(); err != nil {
		pr.Close()
		pw.Close()
		return fmt.Errorf("starting bcftools view: %w", err)
	}
	pw.Close()

	if err := snpCmd.Start(); err != nil {
		pr.Close()
		_ = bcfCmd.Process.Kill()
		_ = bcfCmd.Wait()
		return fmt.Errorf("starting snpEff: %w", err)
	}
	pr.Close()

	commit, abort, streamErr := utils.StreamVCFToBGZFAndTable(
		snpStdout,
		shardVcfGz,
		shardTsv,
		utils.VariantsToTableOptions{
			BSAseq:          opts.BSAseq,
			ShowBar:         false,
			OmitHeader:      omitTsvHeader,
			AnnExpand:       appendSplitAnnotation,
			AnnExpandHeader: snpEffAnnHeaders,
		},
	)
	if streamErr != nil {
		_ = snpCmd.Process.Kill()
		_ = bcfCmd.Process.Kill()
		_ = snpCmd.Wait()
		_ = bcfCmd.Wait()
		if msg := strings.TrimSpace(snpStderr.String()); msg != "" {
			return fmt.Errorf("streaming snpEff shard: %w (snpEff stderr: %s)", streamErr, msg)
		}
		return fmt.Errorf("streaming snpEff shard: %w", streamErr)
	}

	snpErr := snpCmd.Wait()
	bcfErr := bcfCmd.Wait()
	if bcfErr != nil {
		abort()
		if msg := strings.TrimSpace(bcfStderr.String()); msg != "" {
			return fmt.Errorf("bcftools view shard failed: %w: %s", bcfErr, msg)
		}
		return fmt.Errorf("bcftools view shard failed: %w", bcfErr)
	}
	if snpErr != nil {
		abort()
		if msg := strings.TrimSpace(snpStderr.String()); msg != "" {
			return fmt.Errorf("snpEff shard failed: %w: %s", snpErr, msg)
		}
		return fmt.Errorf("snpEff shard failed: %w", snpErr)
	}

	// Shard VCFs are concatenated immediately via bcftools concat --naive, so
	// per-shard indexes are unnecessary.
	return commit(false, opts.Verbose)
}

// scatterSnpEffOneFile annotates vcf in parallel across contig shards, then
// stitches the shard BGZF VCFs (bcftools concat --naive) and shard TSVs
// atomically into snpEffVcfGz and splitTsv.
func scatterSnpEffOneFile(vcf, db, configPath, snpEffVcfGz, splitTsv string, shards [][]string, workers int, opts SnpEffOptions) error {
	heapGB := opts.HeapGB
	if heapGB <= 0 {
		heapGB = snpEffDefaultHeapGB(utils.AvailableMemGB(), workers)
	}
	fmt.Printf("Scattering snpEff across %d shard(s) (%d worker(s), %d GB heap each; -noStats)\n",
		len(shards), workers, heapGB)

	shardDir, err := os.MkdirTemp(filepath.Dir(snpEffVcfGz), ".snpeff-scatter-*")
	if err != nil {
		return fmt.Errorf("creating scatter temp dir: %w", err)
	}
	defer os.RemoveAll(shardDir)

	shardVcfs := make([]string, len(shards))
	shardTsvs := make([]string, len(shards))
	for i := range shards {
		shardVcfs[i] = filepath.Join(shardDir, fmt.Sprintf("shard_%04d.snpEff.vcf.gz", i))
		shardTsvs[i] = filepath.Join(shardDir, fmt.Sprintf("shard_%04d.snpEff_EFF.tsv", i))
	}

	taskCh := make(chan int, len(shards))
	for i := range shards {
		taskCh <- i
	}
	close(taskCh)

	errs := make([]error, len(shards))
	var wg sync.WaitGroup
	for range workers {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for idx := range taskCh {
				errs[idx] = runSnpEffShard(vcf, db, configPath, shards[idx], shardVcfs[idx], shardTsvs[idx], idx > 0, heapGB, opts)
			}
		}()
	}
	wg.Wait()

	for i, e := range errs {
		if e != nil {
			return fmt.Errorf("shard %d (%s): %w", i, shards[i][0], e)
		}
	}

	// Stitch BGZF VCF shards via raw-BGZF bcftools concat --naive (fallback to
	// recompressing bcftools concat --threads if headers differ).
	tmpVcf := strings.TrimSuffix(snpEffVcfGz, ".vcf.gz") + ".tmp.vcf.gz"
	tmpTsv := splitTsv + ".tmp"
	cleanup := func() {
		for _, ext := range []string{"", ".tbi", ".csi"} {
			_ = os.Remove(tmpVcf + ext)
		}
		_ = os.Remove(tmpTsv)
	}
	cleanup()

	vcfListPath := filepath.Join(shardDir, "shards.list")
	if err := os.WriteFile(vcfListPath, []byte(strings.Join(shardVcfs, "\n")+"\n"), 0644); err != nil {
		return fmt.Errorf("writing shard list: %w", err)
	}

	concatErr := utils.RunExec(opts.Verbose, "bcftools", "concat", "--naive", "-f", vcfListPath, "-O", "z", "-o", tmpVcf)
	if concatErr != nil {
		_ = os.Remove(tmpVcf)
		concatErr = utils.RunExec(opts.Verbose, "bcftools", "concat", "--threads", strconv.Itoa(max(1, min(workers, 4))), "-f", vcfListPath, "-O", "z", "-o", tmpVcf)
	}
	if concatErr != nil {
		cleanup()
		return fmt.Errorf("concatenating snpEff VCF shards: %w", concatErr)
	}

	if err := indexVcfGzStrict(tmpVcf, opts.Verbose); err != nil {
		cleanup()
		return fmt.Errorf("indexing concatenated %s: %w", snpEffVcfGz, err)
	}

	if err := concatFilesAtomic(shardTsvs, tmpTsv); err != nil {
		cleanup()
		return fmt.Errorf("concatenating snpEff TSV shards: %w", err)
	}

	// Atomically move index, VCF, and TSV into place.
	for _, ext := range []string{".tbi", ".csi"} {
		_ = os.Remove(snpEffVcfGz + ext)
		if _, sErr := os.Stat(tmpVcf + ext); sErr == nil {
			if rErr := os.Rename(tmpVcf+ext, snpEffVcfGz+ext); rErr != nil {
				cleanup()
				return rErr
			}
		}
	}
	if err := os.Rename(tmpVcf, snpEffVcfGz); err != nil {
		cleanup()
		return err
	}
	if err := os.Rename(tmpTsv, splitTsv); err != nil {
		cleanup()
		return err
	}
	return nil
}

func concatFilesAtomic(inputs []string, dst string) error {
	out, err := os.Create(dst)
	if err != nil {
		return err
	}
	bw := bufio.NewWriterSize(out, 1<<20)
	for _, p := range inputs {
		in, err := os.Open(p)
		if err != nil {
			out.Close()
			return err
		}
		_, cErr := io.Copy(bw, in)
		closeErr := in.Close()
		if cErr != nil {
			out.Close()
			return cErr
		}
		if closeErr != nil {
			out.Close()
			return closeErr
		}
	}
	if err := bw.Flush(); err != nil {
		out.Close()
		return err
	}
	return out.Close()
}
