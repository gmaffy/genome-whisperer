# Parabricks GPU vs CPU benchmark

Run on 2026-12-08. It times genome-whisperer's GPU route (NVIDIA Parabricks) against its
CPU route on the same sample, one route after the other, so the two runs didn't compete
for resources.

**Result: the GPU route was about 8× faster overall, 7.5 min against 60.4 min. On the
chromosome checked, both routes gave identical variant calls.**

## Setup

| | |
|---|---|
| Server | 128 cores, 247 GB RAM |
| GPU | NVIDIA RTX PRO 4000 Blackwell, 24 GB (sm_120), full-memory mode |
| Parabricks | `nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1`, run through Docker (with sudo) |
| genome-whisperer | 2.0.0 (before the 3.0.0 version bump), with the read-group `PU` fix |
| Sample | Tomato CGH89-1, cut down to 8M read pairs (about 3× coverage), paired-end BGISEQ |
| Reference | *S. lycopersicum* v4.1 (`S_lycopersicum_chromosomes.4.00.fa`), 13 sequences |
| Threads | `-t 32` on both routes |
| CPU aligner | `bwa-mem2`, the fastest CPU option and the default (not the slower `bwa`) |

Both routes ran the same two stages:

1. `AlignReads --bqsr --bootstrap`: align, sort, mark duplicates, run a bootstrap variant
   call to get known sites, recalibrate base qualities, then convert to CRAM.
2. `CreateGvcfs --caller gatk`: one gVCF per chromosome (13 in total).

On the GPU these map to `pbrun fq2bam`, `pbrun haplotypecaller`, `pbrun bqsr` and
`pbrun applybqsr`. On the CPU they are `bwa-mem2` + GATK MarkDuplicates /
HaplotypeCaller / BaseRecalibrator / ApplyBQSR.

## Results

| Stage | GPU | CPU | Speedup |
|---|---|---|---|
| Align, sort, mark duplicates | ~1.3 min (fq2bam) | ~4 min (bwa-mem2 + MarkDuplicates) | ~3× |
| BQSR, including the bootstrap HaplotypeCaller | ~1.3 min | ~38 min | ~29× |
| **AlignReads total** (also CRAM conversion and cleanup) | **3.5 min (211 s)** | **42.6 min (2557 s)** | **12×** |
| **CreateGvcfs** (13 per-chromosome gVCFs) | **4.0 min (240 s)** | **17.7 min (1064 s)** | **4.4×** |
| **Total** | **7.5 min (451 s)** | **60.4 min (3621 s)** | **8×** |

Both routes exited with status 0 on both stages.

### Concordance

On chromosome 6, the GPU and CPU (GATK) routes each called 11,961 variants. No variant was
found by only one route, and all 11,961 had identical genotypes.

## How to read these numbers

- **BQSR with bootstrap gains the most.** On the CPU, the bootstrap HaplotypeCaller runs
  as a single job over the whole genome, which took about 32 min. On the GPU it took about
  1 min.
- **The CPU route does some extra work in BQSR.** It runs a second recalibration pass and
  makes a quality plot (`AnalyzeCovariates`), which together add about 6 min. Without
  them, AlignReads is still about 10× faster on the GPU. (The plot step failed in this run
  because R wasn't installed; recalibration itself was not affected.)
- **Deeper samples should gain more.** Each GPU step has a fixed cost for container
  start-up and GPU warm-up, and that cost counts for more on a small 3× test sample. At
  full depth (the whole CGH89-1 sample is about 10 GB of reads), the gap per sample should
  widen. This wasn't measured.
- **A whole cohort will gain less than 8×.** With one GPU, samples go through it one at a
  time, while the CPU route can run up to 4 samples in parallel on 128 cores.

## Caveats found during testing

- fq2bam needs the classic BWA index (`.bwt` and related files), not only the bwa-mem2
  index. `PrepareFastaFile` builds it (with every other installed aligner's index): about 15 min and 1.4 GB for
  tomato.
- Parabricks follows symlinks, so a symlinked reference must have its BWA index next to
  the **real** file. genome-whisperer's own index check doesn't yet account for this.
- Docker access means either membership of the `docker` group (which is equivalent to
  root access) or running with sudo.

## Not tested

- `--gpu auto` falling back to the CPU when a GPU job fails
- DeepVariant on the GPU
- Several samples at once
- Long reads (`pbrun minimap2`)

Raw timings and logs: `~/gw-pbtest/logs/bench_{gpu,cpu}.{times,log}`. Outputs:
`~/gw-pbtest/bench`.
