# Parabricks integration plan

Goal: when a machine meets the requirements, use NVIDIA Parabricks for the slowest
steps (alignment, duplicate marking, BQSR, HaplotypeCaller, DeepVariant). Fall back
to the current CPU tools everywhere else, with as few code changes as possible.

Docs referenced: Parabricks v4.8.0 (`nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1`).

---

## 1. Design principle: swap the backend at the lowest-level calls, keep the file layout

Most of genome-whisperer's complexity sits in the code that plans, resumes and
cleans up runs (`buildPlan`, `processSample`, `discoverValidGvcfs`, `GvcfPath`,
`StageHasCompleted`). All of it works from **file names**. If the Parabricks path
writes the **same files at the same paths** (`<sample>.RGMD.bam`, `*_bqsr.bam`,
`gatk_gvcfs/…g.vcf.gz`, `dv_gvcfs/…g.vcf.gz`), none of that code needs to change.
The merge, filter, annotation, BSA-seq and GeneSpace steps can't tell which backend
produced a file.

So Parabricks is **a backend switch, not a new caller**:

| `--caller` | `--gpu off` (today) | `--gpu on/auto` |
|---|---|---|
| `gatk` | `gatk HaplotypeCaller` | `pbrun haplotypecaller --gvcf` |
| `deepvariant` | `docker … google/deepvariant` | `pbrun deepvariant --gvcf` |

| `--aligner` | `--gpu off` | `--gpu on/auto` |
|---|---|---|
| `bwa-mem` / `bwa-mem2` | `bwa(-mem2) mem \| samtools sort` → `gatk MarkDuplicates` | `pbrun fq2bam` (align + sort + markdup in one step) |
| `bowtie2`, `pbmm2` | unchanged | unchanged (CPU). `pbrun minimap2` comes later, see Phase 4 |

`--merger gatk|glnexus` and every step after gVCFs are not affected.

---

## 2. New code: one file, `utils/parabricks.go` (~250 lines plus tests)

```go
type GPUMode string // "off" | "auto" | "on"

type Parabricks struct {
    Enabled   bool
    Image     string // nvcr.io/nvidia/clara/clara-parabricks:<ver>
    NumGPUs   int
    LowMemory bool   // set automatically when every GPU has <18 GB
    Reason    string // why it is on or off, for the run log
}

func ResolveParabricks(mode GPUMode, version string, numGPUs int) (*Parabricks, error)
func (p *Parabricks) Args(tool string, mounts []string, toolArgs ...string) []string
func (p *Parabricks) Run(verbose bool, tool string, mounts []string, toolArgs ...string) error
```

**Detection (`ResolveParabricks`)**. Every check must pass, otherwise `auto` falls
back to CPU and `on` exits with an error:

1. `docker` is on PATH and `docker info` lists an `nvidia` runtime (Container Toolkit installed).
2. `nvidia-smi --query-gpu=name,memory.total,compute_cap,driver_version --format=csv,noheader`
   reports at least one GPU with:
   - **at least 16 GB** of memory (below 18 GB, set `LowMemory`, which adds `--htvc-low-memory` / `--low-memory`)
   - **compute capability ≥ 7.5** (CUDA archs 75, 80, 86, 89, 90, 100+)
   - a driver compatible with CUDA 13.x (≥ 535 on datacenter/workstation cards, ≥ 610 on consumer cards)
   - no MIG (Parabricks doesn't support it)
3. Host RAM (from `/proc/meminfo`, the same source as `availableMemGB()`) ≥ ~100 GB,
   or a warning if it's below that. The docs size their requirements for 2+ GPUs and
   call a single GPU "supported but not recommended". Warn on that too, but don't block.
4. Optional, only with `on`: a one-time `docker run --rm --gpus all <image> pbrun version` smoke test.

Put the thresholds in named constants at the top of the file so changing them for a
new Parabricks version is a one-line edit. Split out a parse function that takes the
`nvidia-smi` text so it can be unit-tested with canned output.

**Container invocation (`Args`)**. Reuse the approach already in
`buildDeepVariantDockerArgs`, with one simplification: **bind-mount every needed host
directory to the same path inside the container** (`-v /data/x:/data/x`). Paths then
need no rewriting, and the `pbrun` argument lists look exactly like the GATK ones.

```
docker run --rm --gpus all --user <uid>:<gid> \
  -v <dir>:<dir> ... --workdir <outdir> <image> \
  pbrun <tool> ... --num-gpus N --tmp-dir <utils.WorkTmpDir(out)>
```

`--user` and `--tmp-dir` are required. The image runs as root, and without them it
fails with "Could not create temporary directory". `currentDockerUserSpec()` already
exists in `variants/createGvcfs.go`. Move it into `utils` and use it in both places.

**GPU concurrency**. Add a package-level `gpuSlots chan struct{}` sized to
`NumGPUs / gpusPerJob`, using the same pattern as `gatkSlots` in
`alignmentdir/runtime.go`. Every `pbrun` call takes a slot. This one mechanism keeps
the CPU-sized worker pools (`maxParallel = NumCPU/threads`) from starting 30 GPU jobs
on one card. No pool sizes need to change.

---

## 3. Flags (in `cmd/root.go`, 4 lines)

```go
pf.String("gpu", "off", "Use NVIDIA Parabricks where supported: off, auto or on")
pf.String("parabricks-version", "4.8.0-1", "Parabricks container tag")
pf.Int("num-gpus", 0, "GPUs per Parabricks job (0 = all detected)")
pf.Bool("gpu-low-memory", false, "Force Parabricks low-memory modes")
```

Ship with the default `off`. After the concordance check in §7 passes, switch it to `auto`.

Read the flags once:
- `cmd/CreateGvcfs.go` → `variantOptions()` already feeds `CreateGvcfs`, `MergeGvcfs`
  and `CreateSuperVcf`. Add `GPU *utils.Parabricks` to `variants.Options` (one field
  plus about five lines).
- `cmd/AlignReads.go` / `cmd/BQSR.go`: resolve the GPU settings and pass them into
  `RunAlignReadsDir`. Put them in `runtimeOpts` (one field) so `processSample` and
  `runBQSR` have them without new parameters.
- `CheckDeps`: when the GPU path is enabled, add `docker` and `nvidia-smi`. You can
  then drop `bwa-mem2`/`samtools` from the required list for a GPU alignment, because
  the image ships its own `samtools` and `bcftools`.

---

## 4. Integration points (where the code branches)

### 4.1 Alignment: `alignmentdir/dirAlign.go`, `case ReasonAlignFromReads`

Today: `alignPairedReads` writes `sorted.bam`, then `alignment.MarkDuplicates` writes `RGMD.bam`.

GPU branch (about 15 lines):
```go
if opts.gpu.Enabled && (task.aligner == "bwa-mem" || task.aligner == "bwa-mem2") {
    rgmdBamPath = filepath.Join(task.bamDir, sn+".RGMD.bam")   // alignment.RgmdBamPath(sorted)
    err = alignment.Fq2Bam(opts.gpu, task.fwd, task.rev, refFasta, sn, lib, rgmdBamPath,
                           rgmdBamPath+".dup_metrics.txt", verbose)
} else { /* existing two calls */ }
```
`alignment.Fq2Bam` runs
`pbrun fq2bam --ref R --in-fq R1 R2 "@RG\tID:<sn>.1\tSM:<sn>\tLB:<lib>\tPL:ILLUMINA" --out-bam <RGMD.bam> --out-duplicate-metrics <m>`.
It writes `RGMD.bam` directly, the same way `MarkDuplicates` does, and clears the BAM, its index and metrics on failure.

- No `sorted.bam` is produced. `buildPlan` doesn't care, and cleanup only removes the
  files listed in `produced`.
- Next in the plan come `ReasonConvertRgmdBam`, `ReasonIndexRgmdCram` and the rest, all unchanged.
  (fq2bam can write CRAM directly, but keeping BAM means no plan changes. Treat writing
  CRAM directly as a later optimisation.)
- **Index**: fq2bam is BWA-MEM 0.7.17-equivalent. The docs don't say which index it
  reads, so test whether it needs the classic `bwa index` files (`.bwt/.pac/.sa`). If it
  does, call `utils.PrepareFasta(ref, "bwa-mem")` once, before the wave starts, the same
  way `EnsurePbmm2Index` is called.
- Read-group spelling must match `alignment.BwaMem2Align` exactly, or the merge
  (sample names) and `verifyAdoptable` will behave differently.

Apply the same branch to the inline and config routes in `alignment/RunAlignReads.go`,
inside the bwa-mem and bwa-mem2 blocks. The function is long but has the same
"align then MarkDuplicates" shape twice. If you want the smallest Phase 1, do
data-dir mode first and leave these routes for Phase 2.

### 4.2 BQSR: `alignmentdir/dirAlign.go` `runBQSR` + `createBootstrapKnownSites`

- **Known sites given**: replace the `BaseRecalibrator`/`ApplyBQSR` calls with
  `pbrun bqsr --knownSites … --out-recal-file T` and then
  `pbrun applybqsr --in-recal-file T --out-bam <…_bqsr.bam>`. Output names stay the
  same. Skip the second recalibration pass (`recal_table2` / AnalyzeCovariates plots)
  on the GPU path, or keep it on CPU behind `--verbose`. It's a QC artefact only.
- **Bootstrap**: the slow part is the whole-genome `HaplotypeCaller` in
  `createBootstrapKnownSites` (single process, or `scatterHaplotypeCaller` above 1 Gb).
  On the GPU path, replace `wholeGenomeCall` with `pbrun haplotypecaller` (no `--gvcf`)
  and **skip `useScatter`**, since the GPU tool covers the whole genome in one call.
  Keep the Go hard filter (`variants.FilterVcfTo`) as it is.
- Later optimisation, not needed now: when known sites are provided up front, fq2bam
  can produce the recal table in the same pass (`--knownSites … --out-recal-file`).

### 4.3 gVCF calling: `variants/createGvcfs.go`, the worker in `CreateGvcfs`

One extra branch next to the existing `if caller == "gatk" … else CreateGvcfDV`:
```go
switch {
case opts.GPU.Enabled && caller == "gatk":
    _, cErr = CreateGvcfPBHaplotypeCaller(j.sample.Cram, opts.RefFasta, j.seqs, theGVCF, opts.GPU, opts.Verbose)
case opts.GPU.Enabled && caller == "deepvariant" && pbMode(modelType) != "":
    _, cErr = CreateGvcfPBDeepVariant(j.sample.Cram, opts.RefFasta, j.seqs, theGVCF, pbMode(modelType), opts.GPU, opts.Verbose)
case caller == "gatk": … existing …
default:            … existing CreateGvcfDV …
}
```
- Both new functions copy the structure of `createGvcfGATKWithResources` and
  `CreateGvcfDV`: write a temp file, run `RunExec("docker", gpu.Args(...))`, then
  `commitVcfOutput`. Each is about 40 lines.
- Intervals: for a single chromosome use `-L <chrom>`. For the `contigs` group use
  `--interval-file <bed>`. DeepVariant accepts **BED only**. The BED writer already
  exists in `CreateGvcfDV`; factor it out.
- `pbMode`: `WGS`→`shortread`, `WES`→`shortread` plus `--use-wes-model`,
  `PACBIO`→`pacbio`, `ONT_R104`→`ont`. `HYBRID_PACBIO_ILLUMINA` returns `""`, which
  falls back to CPU DeepVariant.
- The paths from `GvcfPath` stay the same (`gatk_gvcfs` / `dv_gvcfs`), so
  `discoverValidGvcfs`, resume and `MergeGvcfs` keep working.
- Concurrency: `gpuSlots` (§2) limits the GPU jobs. The worker count stays the same.
  Per-chromosome jobs pay Parabricks' start-up cost once per chromosome. That's
  acceptable at first, because it keeps the job list and resume logic unchanged.
  (Phase 3 could add a single whole-genome call per sample followed by a
  `bcftools view -r` split into the same per-chromosome files.)

---

## 5. Guard rails: fall back to CPU instead of producing wrong output

Put all of these checks in a single `gpuEligible(refFasta, caller, ploidy, …) (bool, reason)` and log the reason:

| Condition | Why | Action |
|---|---|---|
| **Ploidy other than 1 or 2** | Parabricks `haplotypecaller` supports only haploid and diploid. **This matters for polyploid crops** (cotton AD, wheat, potato, etc.) | CPU for calling. GPU alignment is still fine |
| Contig longer than 2²⁹−1 (`refExceedsBaiLimit`) | The docs don't say whether Parabricks uses BAI or CSI. The pipeline already has special handling for htsjdk's BAI limit on these references | CPU for HC/BQSR/DV until this is tested. Test fq2bam on such a reference before enabling it |
| Very large reference (e.g. above 4–5 Gb) | fq2bam is "tuned for a human reference"; GPU memory needed for the index on a 15 Gb genome is unknown | Try with `--low-memory`. If it fails, retry on CPU |
| A `pbrun` step exits non-zero with `--gpu auto` | Driver, GPU memory or container problems | Retry **that one step** on CPU. Outputs are committed atomically, so a retry is safe. With `--gpu on`, fail instead |
| DV `HYBRID_PACBIO_ILLUMINA` | No Parabricks mode | CPU |

---

## 6. Logging and provenance

- Use distinct `jlog`/`slog` program names (`PARABRICKS_FQ2BAM`,
  `PARABRICKS_HAPLOTYPECALLER`, …) so `StageHasCompleted` and the logs show which backend ran.
- At startup, print one line with the `ResolveParabricks` result:
  `GPU: Parabricks 4.8.0-1 on 2× L40 (48 GB), low-memory=false`, or
  `GPU: off (reason: compute capability 6.1 < 7.5)`.
- Optional: have `ScanAlignments`/`ScanWarehouse` report the backend by reading the
  `@PG` line in BAMs and the `##source` header in gVCFs. This is useful when a cohort
  mixes CPU and GPU samples.

---

## 7. Validation before switching the default to `auto`

1. **Unit tests** (no GPU needed). This repo already tests command builders this way:
   - the `nvidia-smi` parser with canned output (0 GPUs, 1×T4 16 GB, 2×A100 80 GB, MIG, old driver)
   - `Parabricks.Args` for fq2bam, haplotypecaller and deepvariant, including mounts, `--user` and `--tmp-dir`
   - `pbMode` mapping and the `gpuEligible` fallback cases
2. **Concordance test** on a real GPU box, using one small-genome sample and one large-genome sample:
   - Compare the CPU and GPU `RGMD.bam`: `samtools flagstat` and duplicate rate should be within 0.1%.
   - Compare the CPU and GPU gVCFs, then the joint VCF:
     `bcftools isec` / `bcftools stats`. Aim for ≥ 99.5% SNP concordance after `HardFilterVCFs`.
   - Run the full `CreateSuperVcf` on both and diff the GeneSpace candidate list. This
     is the result users actually look at.
3. Record wall-clock and cost per sample so `--gpu auto` is justified by measured gains.

---

## 8. Phasing and change footprint

| Phase | Scope | Files touched | Approx. LOC |
|---|---|---|---|
| **1 ✅ done** | `utils/parabricks.go` (detection, Args, slots) + flags + **gVCF calling** (HC + DV) | new file, `cmd/root.go`, `cmd/CreateGvcfs.go`, `variants/createGvcfs.go` | ~400 incl. tests |
| **2 ✅ done** | **fq2bam** + BQSR + bootstrap HaplotypeCaller in data-dir mode | `alignmentdir/dirAlign.go`, `alignmentdir/runtime.go`, `alignment/helper.go`, `cmd/AlignReads.go` (+ new `alignment/parabricks.go`, `alignmentdir/parabricks.go`) | ~250 + tests |
| **3 ✅ done** | Inline/config alignment routes, the `BQSR` command (`cmd/BQSR.go`), bootstrap HC on GPU, whole-genome-per-sample calling | `alignment/RunAlignReads.go`, `alignment/baseRecal.go`, `variants/createGvcfs.go` | ~200 |
| **4 ✅ done** | `pbrun minimap2` for long reads (HIFI/CCS/ISOSEQ; pbmm2 stays the fall back), CRAM written directly from fq2bam behind `--gpu-direct-cram` | `alignment/parabricks.go`, `alignmentdir/dirAlign.go`, `alignmentdir/parabricks.go`, `utils/parabricks.go`, `cmd/root.go`, `cmd/CreateGvcfs.go` | ~150 + tests |

Phase 1 comes first because gVCF calling is where most CPU time goes, and the change
there is one switch inside one worker loop.

**Unchanged**: `buildPlan`, file naming, `GvcfPath`, `MergeGvcfs`/GLnexus, `fastfilter.go`,
annotation, BSA-seq, GeneSpace, marker design, warehouse scanning.

---

## 9. Open questions to answer on real hardware

1. Does fq2bam need a `bwa` index, or can it use a `bwa-mem2` index? (Not stated in the docs.)
2. Does Parabricks write or read **CSI** indexes, i.e. does it work on references with
   contigs longer than 512 Mb? (Not stated in the docs.)
3. Does `pbrun haplotypecaller` read CRAM inputs whose `.crai` covers those long
   contigs, or does it need a BAM, as `gatkReadsNeedBam` requires for GATK?
4. How much GPU memory does fq2bam need for references larger than about 5 Gb?
5. Can older gVCFs be mixed with GPU gVCFs in a single joint call? Expected yes for HC,
   but confirm with `GenomicsDBImport` and with GLnexus for DV.
