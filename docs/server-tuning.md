# Running genome-whisperer efficiently on a server

How genome-whisperer decides how many jobs to run, and which settings make the best
use of a machine's cores, memory and disks. The numbers are for the plennegy server
(below) but the reasoning applies anywhere: put your own machine's cores, RAM and
disks into it.

## The plennegy server

| Resource | What it is |
|---|---|
| CPU | 2 × Xeon Gold 6548Y+: 64 cores, 128 threads |
| RAM | 247 GB |
| GPU | 1 × NVIDIA RTX PRO 4000 Blackwell, 24 GB |
| `/data` | 55 TB spinning-disk array: inputs and outputs |
| `/scratch` | 3.5 TB SSD, otherwise idle |
| `/` (and `/home`, `/var/tmp`) | 416 GB NVMe mirror, shared with the operating system |
| `/tmp` | 124 GB **tmpfs: it lives in RAM** |

## How genome-whisperer sizes its work

Nearly every stage runs **128 ÷ `-t`** jobs at once (the core count divided by
`--threads`, default 4) and gives each job `-t` threads. Java heap sizes are then worked
out from the memory free at start-up. Two consequences:

- `-t` is the main control. A small `-t` means many jobs at once, a large `-t` fewer,
  bigger ones.
- **The number of alignment jobs ignores the aligner's own memory** (the index it
  loads plus `samtools sort`), so for anything but small genomes `-t` has to be raised
  by hand or the run can be killed for running out of memory.

## 1. Temporary files: put them on fast local disk, not in RAM

Left alone, genome-whisperer puts:

| What | Where | Problem here |
|---|---|---|
| Small scratch (GATK walkers, indexes) | `$TMPDIR`, else `/tmp` | `/tmp` is RAM: it competes with the jobs for memory |
| Large spill (`samtools sort`, MarkDuplicates) | `/tmp` unless it is RAM, then `/var/tmp` | `/var/tmp` is the 416 GB system disk: a big run can fill it |
| GenomicsDB workspaces (MergeGvcfs) | `--local-work-dir`, default `~/.genome-whisperer/merge-work` | also on the system disk |

`GENOME_WHISPERER_TMPDIR` sends all of genome-whisperer's scratch and spill to one
directory, and `TMPDIR` covers the tools that use the system temp directory
(GenomicsDBImport and others). On this server that directory should be on `/scratch`:

```bash
sudo install -d -m 1777 /scratch/gw      # shared and sticky, like /tmp
```

For MergeGvcfs and CreateSuperVcf also pass `--local-work-dir /scratch/gw/merge-work`.

### Choosing the directory per machine

The module sets both variables when it is loaded, choosing on each machine the first
usable (existing and writable) directory from:

1. the path in `/etc/genome-whisperer/tmpdir`, if that file exists (a one-line,
   per-machine choice);
2. `/scratch/gw`;
3. `/var/tmp`.

So a machine with `/scratch/gw` uses it, a machine without falls back to `/var/tmp`, and
any machine can be pointed elsewhere without touching the modulefile:

```bash
sudo install -d /etc/genome-whisperer
echo /fastdisk/gw | sudo tee /etc/genome-whisperer/tmpdir      # this machine only
sudo install -d -m 1777 /fastdisk/gw
```

Delete the file to go back to the defaults. Changes apply to the next `module load`.

The block that does this, in `/opt/genome-whisperer/modulefiles/genome-whisperer/.common`
(new installs get it from `scripts/install-modules.sh`; add it by hand to an existing
`.common`):

```tcl
# Scratch for temporary files, chosen on each machine: the path in
# /etc/genome-whisperer/tmpdir if set, else /scratch/gw, else /var/tmp
# (the first that exists and is writable). pushenv restores the user's own
# TMPDIR when the module is unloaded.
set tmpCandidates {}
if {[file readable /etc/genome-whisperer/tmpdir]} {
    set fh [open /etc/genome-whisperer/tmpdir]
    lappend tmpCandidates [string trim [read $fh]]
    close $fh
}
lappend tmpCandidates /scratch/gw /var/tmp
foreach d $tmpCandidates {
    if {$d ne "" && [file isdirectory $d] && [file writable $d]} {
        pushenv GENOME_WHISPERER_TMPDIR $d
        pushenv TMPDIR $d
        break
    }
}
```

A user can still choose their own for one session by setting the variables after
`module load`:

```bash
module load genome-whisperer
export GENOME_WHISPERER_TMPDIR=/scratch/$USER TMPDIR=/scratch/$USER
```

Without the module (for example a binary run by full path), set the same two variables
in the shell or job script.

## 2. `-t` for each command

| Command | What `-t` controls | With the default `-t 4` | Use |
|---|---|---|---|
| **AlignReads**, genome under 1 Gbp (tomato, cucurbits, beans, cabbage, carrot) | 128/t samples at once, each with t aligner threads and a `samtools sort` using t × 1 GB | 32 samples × (~4.5 GB index + 4 GB sort) ≈ 270 GB, which can run out of memory, and 32 streams on spinning disks | **`-t 16`**: 8 samples, ~170 GB |
| **AlignReads**, pepper and sweetcorn (2–4 Gbp) | same | ~800 GB: certain to run out of memory | **`-t 32`**: 4 samples, ~210 GB |
| **AlignReads**, onion (13–16 Gbp) | same. Onion has no bwa-mem2 index (building one needs ~400 GB of RAM), so use classic bwa (~28 GB loaded) | runs out of memory | **`-t 64 --aligner bwa-mem`**: 2 samples |
| **AlignReads `--gpu on`** | samples take turns on the single GPU | – | **`-t 32`** |
| **CreateGvcfs** | 128/t HaplotypeCaller jobs, one per sample and chromosome, each with t PairHMM threads; heaps sized automatically (2–12 GB) | fine when samples × chromosomes ≥ 32 | **`-t 4`** for cohorts; **`-t 8`** for 1–3 samples, so all the cores are used |
| **MergeGvcfs** | jobs = the smallest of 128/t, free RAM ÷ 8 GB, and the number of chromosome groups | about 12 jobs, set by the chromosome count | default `-t`, plus `--local-work-dir /scratch/gw/merge-work` |
| **VariantAnnotation** (snpEff) | number of snpEff pieces run in parallel, also limited by RAM | only 4 pieces | **`-t 16`** |
| **CreateSuperVcf** | one `-t` for every stage it runs | – | **`-t 8`**: a compromise between variant calling and annotation |
| **GoBSAseq** | 128/t jobs | fine | default |
| **PrepareFastaFile**, all genomes | see `scripts/prepare-all-genomes.sh` | – | its defaults: 6 genomes at a time, `-t 16`, memory-budgeted |

Where the alignment figures come from: bwa-mem2 holds about 5.5 GB per Gbp of genome
in memory (its `.0123`, `.bwt.2bit.64` and `.pac` files), classic bwa about 1.75 GB per
Gbp, and `samtools sort` uses 1 GB per thread. For a genome not listed, aim for
`(samples at once) × (index + t GB) ≤ ~200 GB`.

## 3. Optional: limit Java's garbage-collection threads

The alignment-stage GATK tools (MarkDuplicates, BQSR, bootstrap calling) are started
without a limit on garbage-collection threads, so on 128 threads each Java process
starts about 80 of them, and up to 8 such processes run at once. Setting a default
calms this; the explicit `-XX:ParallelGCThreads=2` the variant-calling stages pass
still overrides it:

```bash
export JAVA_TOOL_OPTIONS="-XX:ParallelGCThreads=4"
```

The only side effect is a harmless `Picked up JAVA_TOOL_OPTIONS` line on stderr every
time Java starts.

## 4. Habits

- **One large run at a time.** Each run sizes itself from the memory free when it
  starts and does not know about any other run started later.
- **Use `--gpu on` for alignment with BQSR** when you can. On the CPU, bootstrap calling
  and BQSR are capped (see below); one GPU job replaces that work. On a 3× tomato sample
  AlignReads with BQSR was 12× faster on the GPU
  ([benchmark](parabricks-gpu-vs-cpu-benchmark.md)).
- **Run long jobs in `tmux` or `screen`**, so a dropped connection doesn't kill them.

## Limits that settings can't change (they need code changes)

- **The alignment stage caps GATK at 8 Java processes with 4 PairHMM threads each**, so
  bootstrap calling and BQSR use at most about 32 of the 128 threads whatever `-t` is.
- **The number of parallel alignment samples ignores the aligner's index memory**,
  which is why `-t` must be raised by hand for larger genomes (section 2).
- **`samtools sort` uses a fixed 1 GB per thread.**
- **The GPU benchmark's CreateGvcfs comparison was unfair to the CPU.** It ran with
  `-t 32`, so only 4 HaplotypeCaller jobs ran at once. With `-t 8` the CPU would have
  been noticeably faster, so the GPU's real advantage at that step is smaller than the
  4.4× measured.
