# genome-whisperer (v3.1.0)

A command-line toolkit for plant genomics, written in Go. It takes sequencing reads
to annotated variants, QTLs, ranked candidate genes and KASP/flanking markers, with
optional GPU acceleration through NVIDIA Parabricks.

```
reads ─► AlignReads ─► VariantCalling ─► VariantAnnotation ─► GoBSAseq ─► GeneSpace / MarkerDesignPipeline
         (+ BQSR)      (gVCFs → joint     (snpEff + PRGdb +    (QTLs)      (candidate genes / markers)
                        VCF → filter)      descriptions =
                                           "superVCF" table)
                       └────────────── CreateSuperVcf ──────────────┘
```

Every stage is its own subcommand. Run one on your own files, or chain them through
a standard data directory or a config file. Finished steps are detected and skipped,
so an interrupted run resumes where it stopped.

---

## Installation

### Single user

Requires Go 1.27.4+.

```bash
git clone https://github.com/gmaffy/genome-whisperer.git
cd genome-whisperer
go build -o genome-whisperer .
```

### Shared server (multiple users)

Follow [`step-by-step-gw-installation.md`](step-by-step-gw-installation.md). It
installs every dependency and puts each build in its own version directory, with a
`current` link selecting the one people run:

```
/opt/genome-whisperer/<version>/bin/genome-whisperer    one directory per build (git describe)
/opt/genome-whisperer/current -> <version>              the active version
/usr/local/bin/genome-whisperer -> /opt/genome-whisperer/current/bin/genome-whisperer
/opt/genome-whisperer/deps/                             snpEff, GATK, GLnexus
```

Updating or rolling back is one link change; earlier versions stay runnable by full path.

Prefer `module load genome-whisperer`? [`step-by-step-gw-module_install.md`](step-by-step-gw-module_install.md)
installs the same layout as Environment Modules instead: one module per version, nothing
in `/usr/local/bin`, and snpEff, GATK, bwa-mem2, pbmm2 and GLnexus on the PATH only while the
module is loaded. `sudo scripts/install-modules.sh` runs that guide's steps in one go.
`scripts/install-shared.sh` does the whole install in one go:

```bash
sudo scripts/install-shared.sh --group-umask        # first install: dependencies + this version
git pull && sudo scripts/install-shared.sh --skip-apt   # later: install and switch to the new version
scripts/install-shared.sh --list                    # installed versions, * marks current
sudo scripts/install-shared.sh --activate <version> # switch or roll back
```

Add `--no-activate` to install a version without switching to it, `--with-glnexus`
for GLnexus, and `--docker-users u1,u2` for GPU/DeepVariant users. Add `--modules` to
install as Environment Modules instead (GATK 4.7.0.0 on the default Java; `--activate`
then sets the module default). Later runs detect the mode by themselves. See `--help`.

### External tools

Each command checks its own dependencies before it starts. Install only what you use:

| Stage | Tools |
|---|---|
| Alignment | `samtools`, `gatk`, Java 17, plus `bwa`, `bwa-mem2`, `bowtie2` or `pbmm2` (+ `pbmarkdup`) |
| BQSR quality plots (optional) | `Rscript` with R packages `ggplot2`, `gplots`, `gsalib` |
| Variant calling | `gatk`, `bcftools`, `tabix`; DeepVariant adds `docker`; GLnexus adds `glnexus_cli`, `bgzip` |
| GPU (optional) | `docker`, `nvidia-smi`, NVIDIA Container Toolkit; see [GPU acceleration](#gpu-acceleration-nvidia-parabricks) |
| Annotation | `snpEff`, `java` (`bcftools` for parallel scatter-gather on indexed VCFs) |
| PRG hits | `blastp` (BLAST+) and a PRGdb protein BLAST database |
| Marker design | `bcftools` |
| GoPan | `gffread`, `MAC2.0`, `megahit`, `masurca`, `seqtk`, `bedtools`, `bwa`, `bowtie2` |

Without the R packages, CPU BQSR still recalibrates; only the QC plot PDF is skipped.

---

## Commands

| Stage | Command | Purpose |
|---|---|---|
| **Setup** | `PrepareFastaFile` | Index a reference: `.fai`, GATK `.dict`, BLAST db, and an index for every installed aligner; corrupt or stale indexes are rebuilt |
| | `CreateSnpEffDB` | Build a snpEff database from FASTA, GFF3, proteins and CDS |
| | `GetProtPrgTopHits` | BLAST proteins against PRGdb; keep the best hit per protein |
| **Alignment** | `AlignReads` | Align short or long reads, mark duplicates, optional BQSR |
| | `BQSR` | Recalibrate duplicate-marked BAMs (known sites or bootstrap) |
| | `ScanAlignments` | Report each sample's alignment state without changing anything |
| **Variant calling** | `VariantCalling` | gVCFs → joint genotyping → hard filtering |
| | `CreateGvcfs` / `MergeGvcfs` | Run only the gVCF or the joint-genotyping stage |
| | `HardFilterVCFs` | Parallel streaming SNP/INDEL hard filters |
| | `GetVariantType` | Subset a VCF to `SNP`, `INDEL`, `MNP` or `MIXED` |
| | `CreateSuperVcf` | `VariantCalling` + `VariantAnnotation` end to end |
| **Annotation** | `VariantAnnotation` | snpEff + PRG hits + gene descriptions → superVCF table |
| | `RunSnpEff` / `AddPrg` / `AddGeneDescriptions` | The individual annotation stages |
| **QTL & candidates** | `GoBSAseq` | Bulk segregant analysis → QTLs |
| | `GeneSpace` | Rank candidate genes in a QTL window |
| | `MarkerDesignPipeline` | Design wobbled flanking markers for QTLs |
| **Pangenome** | `GoPan` | Iterative mapping-and-assembly pangenome |
| **Utilities** | `CreateTemplate` | Write a `config.txt` template |
| | `ScanWarehouse` | Inventory sequencing storage (NDJSON report) |

Run `genome-whisperer <Command> --help` for every flag and more examples.

---

## Input modes

Most pipeline commands take their inputs in one of three ways:

1. **Data directory** (`--data-dir --species --ref-version`, plus `--reference` or
   `--genomes-dir`). Samples are discovered from `clean_reads/` folders, and outputs
   are written beside them:
   ```
   <data-dir>/<species>/<project>/<sample>/clean_reads/*_1.fastq.gz, *_2.fastq.gz
   <data-dir>/<species>/<project>/<sample>/reference_genomes/<ref-version>/bams/
   <data-dir>/<species>/<project>/<sample>/reference_genomes/<ref-version>/{gatk_gvcfs|dv_gvcfs}/
   <data-dir>/<species>/MERGED_VCFs/<ref-version>/<caller>_<merger>/
   ```
   With `--genomes-dir`, the reference and the annotation inputs (snpEff database,
   PRG hits, gene descriptions) are found in the genome directory: see
   [Genome directory](#genome-directory).
2. **Config file** (`--config config.txt`, template from `CreateTemplate`). Flags override config values.
   ```text
   OutputDir: <output directory>
   Reference: <reference fasta>
   gff: <gff3>            proteins: <protein fasta>      cds: <cds fasta>
   ReadPair: <forward reads> <reverse reads> <sample name> <library name>
   SingleEndReads: <reads> <sample name> <library name>
   bam: <bam/cram>        BSAseqBam: <bam/cram> <HIGH_PARENT|LOW_PARENT|HIGH_BULK|LOW_BULK>
   VCF: <vcf>             gvcf: <gvcf>
   ```
   For BSA-seq `ReadPair` lines, set the library name to `HIGH_PARENT`, `LOW_PARENT`, `HIGH_BULK` or `LOW_BULK`.
3. **Inline flags**: `--reference`, `-1/-2`, `--bam`, `--out-dir` and so on.

<details>
<summary><strong>Common flags</strong></summary>

| Flag | Default | Description |
|---|---|---|
| `-r, --reference` / `--ref-version` / `-s, --species` | | Reference FASTA, its version label, species |
| `-g, --genomes-dir` | | Directory of prepared reference genomes; reference and annotation files are found there (see [Genome directory](#genome-directory)) |
| `-c, --config` / `-d, --data-dir` | | Config file / data directory root |
| `-b, --bam`, `-o, --out-dir`, `-l, --log` | | Inputs, output directory, run log |
| `-t, --threads` | `4` | Threads per job |
| `-v, --verbose` | | Stream external tool output |
| `--aligner` | `bwa-mem2` | `bwa-mem`, `bwa-mem2`, `bowtie2`, `pbmm2` |
| `--preset` | `HIFI` | pbmm2 preset: `SUBREAD`, `CCS`, `HIFI`, `ISOSEQ`, `UNROLLED` |
| `--alignment-fmt` | `bam` | `bam` or `cram` |
| `--bqsr`, `-k, --known-sites`, `--bootstrap` | | BQSR, with known sites or bootstrapped from the data |
| `--caller` / `--merger` | `gatk` / `gatk` | `gatk` or `deepvariant` / `gatk` or `glnexus` |
| `--model-type`, `--deepvariant-version` | `WGS`, `1.10.0` | DeepVariant model and container tag |
| `--merge-jobs`, `--local-work-dir`, `--no-merging` | | Joint-genotyping concurrency, scratch dir, stop after gVCFs |
| `--database`, `--canonical`, `--no-snpeff-stats`, `--up-down-stream-len` | | snpEff options |
| `--bsaseq` | | `RunSnpEff`, `AddPrg`, `AddGeneDescriptions`: also export `AD`, `DP`, `GQ` columns |
| `--gff`, `--protein` | | Annotation inputs (found in `--genomes-dir` when not given) |
| `--prg`, `--gene-description-tsv` | | PRG top-hits table, `gene_id<TAB>description` file (found in `--genomes-dir` when not given) |
| `--gatk-log-level` | `INFO` | `DEBUG`, `INFO`, `WARNING`, `ERROR` |
| `--quick`, `--skip-verification` | | Header-only input checks / no input checks |
| `--gpu` and related | `off` | See [GPU acceleration](#gpu-acceleration-nvidia-parabricks) |

</details>

---

## Usage

### Prepare a reference and annotation databases

```bash
genome-whisperer PrepareFastaFile --reference genome.fa -t 16   # every installed aligner; --aligner X for one only
genome-whisperer CreateSnpEffDB --reference genome.fa --gff genes.gff3 --protein proteins.fa \
  --cds cds.fa --species squash --ref-version v1.1
# CDS/protein record names are matched to the GFF3 transcripts automatically
# (Phytozome, GWH, Ensembl, NCBI, ITAG, MaizeGDB, gene-named records); sources are not modified.
genome-whisperer GetProtPrgTopHits --protein proteins.fa --prg-db prgdb.fa \
  --species squash --ref-version v1.1 --threads 16      # → SQUASHV1.1_PRG_TOP_HITS.txt

# The same from the genome directory: inputs found, outputs written where the other commands look
genome-whisperer CreateSnpEffDB --genomes-dir /genomes --species squash --ref-version v1.1
genome-whisperer GetProtPrgTopHits --genomes-dir /genomes --species squash --ref-version v1.1 \
  --prg-db prgdb.fa --threads 16
```

### Genome directory

With `--genomes-dir`, `--species` and `--ref-version`, every command finds the files
it needs in the genome's directory (species and version match ignoring case):

```
<genomes-dir>/<species>/<version>/assembly/<reference>.fa[.gz] + .dict
<genomes-dir>/<species>/<version>/annotation/<species>_<version>_genes.gff3.gz
                                            /<species>_<version>_cds.fasta.gz
                                            /<species>_<version>_protein.fasta.gz
                                            /<species>_<version>_gene_descriptions.txt
                                            /<SPECIES><VERSION>_PRG_TOP_HITS.txt
```

The GFF3, CDS and protein are written by `scripts/standardise-annotation.py`, the PRG
file by `GetProtPrgTopHits`. Only these exact names are used. The snpEff database is
`<species><version>` (e.g. `pepperCM334`), and is built from the genome's files the first
time an annotation command needs it.

| Command | Found in the genome directory |
|---|---|
| `CreateSuperVcf`, `VariantAnnotation` | snpEff database (built if missing), PRG hits, gene descriptions |
| `RunSnpEff` | snpEff database (built if missing) |
| `CreateSnpEffDB` | reference, GFF3, CDS, protein |
| `GetProtPrgTopHits` | protein (renamed to snpEff's transcript IDs before BLAST); output to `annotation/` |
| `AddPrg` / `AddGeneDescriptions` | PRG hits / gene descriptions |
| `GeneSpace` | GFF3, PRG hits, gene descriptions |
| `MarkerDesignPipeline`, `AlignReads`, `CreateGvcfs`, `VariantCalling`, `ScanAlignments` | reference |

A file flag given on the command line (`--database`, `--prg`, `--gff`, …) always wins. A
missing reference, GFF3, CDS or protein stops the run; missing PRG hits or gene
descriptions are a warning, and those columns are left out.

### Align reads

```bash
# A whole data directory, with BQSR bootstrapped from the data
genome-whisperer AlignReads --data-dir /data --species squash --ref-version v1.1 \
  --genomes-dir /genomes --bqsr --bootstrap --threads 32

# One paired-end sample
genome-whisperer AlignReads -1 R1.fq.gz -2 R2.fq.gz --sample S1 --library L1 \
  --reference genome.fa --out-dir aln --bqsr --bootstrap

# PacBio HiFi reads
genome-whisperer AlignReads --single-end hifi.fq.gz --sample S1 --library L1 \
  --reference genome.fa --out-dir aln --aligner pbmm2 --preset HIFI

# Check what each sample still needs, without running anything
genome-whisperer ScanAlignments --data-dir /data --species squash --ref-version v1.1 --genomes-dir /genomes
```

Each sample gets one read group: `ID:<sample>.1 SM:<sample> LB:<library> PL:BGISEQ PU:<sample>.1`.
`AlignReads` exits with a non-zero status if any sample fails, so scripts and
schedulers can detect a failed run.

### Call, annotate and filter variants

```bash
# gVCFs → joint VCF → hard filter (GATK; outputs under MERGED_VCFs/<ref>/gatk_gatk/)
genome-whisperer VariantCalling --data-dir /data --species squash --ref-version v1.1 --genomes-dir /genomes

# DeepVariant + GLnexus for long reads
genome-whisperer VariantCalling --data-dir /data --species squash --ref-version v1.1 \
  --caller deepvariant --merger glnexus --model-type PACBIO

# Calling and annotation in one go → <...>_SUPER_VCF.tsv
# (snpEff database, PRG hits and gene descriptions from --genomes-dir)
genome-whisperer CreateSuperVcf --data-dir /data --species squash --ref-version v1.1 \
  --genomes-dir /genomes

# Annotate an existing VCF
genome-whisperer VariantAnnotation -V joint.filtered.vcf.gz --genomes-dir /genomes \
  --species squash --ref-version v1.1

# ... or with every input given explicitly
genome-whisperer VariantAnnotation -V joint.filtered.vcf.gz --database squashv1.1 \
  --prg SQUASHV1.1_PRG_TOP_HITS.txt --gene-description-tsv desc.tsv
```

Annotation always writes **two superVCF tables** beside the VCF. snpEff runs once for both:

| File | Per-sample columns | Use it for |
|---|---|---|
| `<stem>.snpEff_EFF_SUPER_VCF.tsv` | `<sample>.GT` | `GeneSpace`, `MarkerDesignPipeline`, browsing |
| `<stem>.bsaseq.snpEff_EFF_SUPER_VCF.tsv` | `<sample>.GT`, `.AD`, `.DP`, `.GQ` | BSA-seq and anything that needs read depths |

Each row is one variant: site (`CHROM POS REF ALT QUAL TYPE`), the per-sample columns,
the snpEff effect, impact, gene and transcript, and the PRG hit (`PercIdent`, `Eval`,
`Description`). For a data-directory run they land in
`MERGED_VCFs/<ref>/<caller>_<merger>/`, e.g.
`SQUASH.v1.1.gatk_gatk.all.hard_filtered.bsaseq.snpEff_EFF_SUPER_VCF.tsv`.

`VariantCalling` filter flags include `--no-hard-filter`, `--light-filtering`,
`--min-gq` (`20`) and per-metric SNP/INDEL thresholds (`--min-qd-*`, `--max-fs-*`, …).

### Map QTLs, rank candidate genes, design markers

```bash
# BSA-seq: parents (-H/-L) and bulks (-A/-B), from a VCF, BAMs (--config) or reads
genome-whisperer GoBSAseq -V cohort.vcf.gz -H ResParent -L SusParent -A ResBulk -B SusBulk \
  -n 20 -m 20 -p F2 -o bsa

# Rank genes in a QTL window → GeneSpace_<chrom>_<start>-<stop>.xlsx / .tsv
genome-whisperer GeneSpace --gff genes.gff3 -V cohort_SUPER_VCF.tsv \
  --chrom Chr04 --start 1200000 --stop 2400000 --res-lines R1,R2 --sus-lines S1,S2 \
  --prg SQUASHV1.1_PRG_TOP_HITS.txt --gene-description-tsv desc.tsv -o genespace

# Markers with 50 bp wobbled flanks for each QTL
genome-whisperer MarkerDesignPipeline -V cohort_SUPER_VCF.tsv --qtls bsa/<qtls>.xlsx \
  --res-lines R1,R2 --sus-lines S1,S2 --gvcf joint.vcf.gz --marker-db markers.xlsx \
  --crop Cmos --trait pc --reference genome.fa -o markers
```

`GeneSpace` scores each gene on two axes: the most damaging variant that splits the
resistant and susceptible lines (0–4), and its function from PRGdb hits and the
description (0–3). Genes are then tiered **A** (lead) to **D** (positional only).
Scoring details: [`gene_space_review.md`](gene_space_review.md).

### Other

```bash
genome-whisperer GoPan --config config.txt --assembler mac        # or megahit, masurca
genome-whisperer CreateTemplate                                   # writes ./config.txt
genome-whisperer ScanWarehouse --mounts /mnt/nas1 --mounts /mnt/nas2 --report warehouse.ndjson
```

---

## GPU acceleration (NVIDIA Parabricks)

Add `--gpu on` (GPU required) or `--gpu auto` (use the GPU when the machine qualifies,
otherwise CPU, and retry any failed GPU job on the CPU) to `AlignReads`, `BQSR`,
`CreateGvcfs`, `VariantCalling` or `CreateSuperVcf`. Outputs are the same files at the
same paths as a CPU run, so resuming, cleanup and merging work across both.

```bash
genome-whisperer AlignReads --data-dir /data --species squash --ref-version v1.1 \
  --genomes-dir /genomes --aligner bwa-mem --bqsr --bootstrap --gpu on --threads 32
genome-whisperer CreateGvcfs --data-dir /data --species squash --ref-version v1.1 \
  --genomes-dir /genomes --gpu on
```

| Step | CPU | GPU |
|---|---|---|
| Align, sort, mark duplicates (`bwa-mem`/`bwa-mem2`) | `bwa mem \| samtools sort` + `MarkDuplicates` | `pbrun fq2bam` |
| BQSR | `BaseRecalibrator` + `ApplyBQSR` (+ QC pass and plot) | `pbrun bqsr` + `pbrun applybqsr` |
| Bootstrap known sites | HaplotypeCaller | `pbrun haplotypecaller` |
| gVCFs | HaplotypeCaller / DeepVariant, one job per chromosome | one `pbrun haplotypecaller` / `deepvariant` per sample, split into the same per-chromosome gVCFs |
| Long reads (`HIFI`/`CCS`/`ISOSEQ`, data-dir) | `pbmm2 align` | `pbrun minimap2` |

**Requirements**

- An NVIDIA GPU with at least 16 GB and compute capability 7.5 or higher (low-memory
  modes switch on automatically below 18 GB), `nvidia-smi`, Docker and the NVIDIA
  Container Toolkit.
- The user running genome-whisperer must be able to use Docker (be in the `docker`
  group, which is equivalent to root access).
- `fq2bam` needs a **classic BWA index** (`genome.fa.bwt` etc.), not a bwa-mem2 index.
  Build it once per reference with `PrepareFastaFile` (it indexes for every installed aligner, bwa included); if it is
  missing and `bwa` is installed, `AlignReads` builds it beside the reference. Point
  `--reference` at the real FASTA file, not a symlink: Parabricks looks for the index
  beside the file the link resolves to.
- The first `--gpu` run downloads the Parabricks image (about 7.5 GB) unless it was
  pulled in advance.

**Limits**: references with a contig over 512 Mb and the `HYBRID_PACBIO_ILLUMINA`
DeepVariant model stay on the CPU. `GoBSAseq` and `GoPan` ignore `--gpu`. The GPU BQSR
route skips the second recalibration pass and the QC plot.

| Flag | Default | Meaning |
|---|---|---|
| `--gpu` | `off` | `off`, `auto` or `on` |
| `--parabricks-version` | `4.8.0-1` | Container tag of `nvcr.io/nvidia/clara/clara-parabricks` |
| `--num-gpus` | `1` | GPUs per job; jobs run in parallel across the remaining GPUs |
| `--gpu-low-memory` | off | Force low-memory modes |
| `--gpu-direct-cram` | off | `AlignReads --data-dir`: fq2bam writes the CRAM directly (Parabricks chooses the CRAM version) |

**Measured** on one RTX PRO 4000 Blackwell (24 GB) against a 128-core CPU run with
bwa-mem2, both at 32 threads, for one tomato sample (8 M read pairs, about 3× coverage):

| Stage | GPU | CPU | Speedup |
|---|---|---|---|
| `AlignReads --bqsr --bootstrap` | 3.5 min | 42.6 min | 12× |
| `CreateGvcfs` | 4.0 min | 17.7 min | 4.4× |
| Total | 7.5 min | 60.4 min | 8× |

GPU and CPU calls were identical on the chromosome checked (11,961 of 11,961 variants,
same genotypes). With one GPU, samples are processed one at a time, so a cohort gains
less than a single sample. See [`PARABRICKS_PLAN.md`](PARABRICKS_PLAN.md) for the design.

---

## Development

```bash
go build ./...
go vet ./...
go test ./...
```

| Package | Contents |
|---|---|
| `cmd/` | Cobra commands and shared flags (`root.go`) |
| `alignment/`, `alignmentdir/` | Alignment, BQSR, Parabricks alignment, data-directory planner and scanner |
| `variants/` | gVCF creation (CPU and GPU), GenomicsDB/GLnexus merging, hard filtering |
| `annotation/` | snpEff scatter-gather, `INFO/ANN` parsing, PRG BLAST, superVCF enrichment |
| `bsaseq/` | BSA-seq QTL detection |
| `genespace/` | Candidate gene ranking and Excel/TSV reports |
| `markerdesign/` | QTL slicing, genotype simplification, wobbled flank design |
| `pangenome/` | GoPan |
| `warehouse/` | Sequencing storage inventory |
| `utils/` | Config parsing, streaming VCF/TSV, dependency checks, Parabricks detection, logging |

Architecture notes: [`docs/architecture.html`](docs/architecture.html).
Choosing `--threads`, memory and temporary-file locations for a machine:
[`docs/server-tuning.md`](docs/server-tuning.md). CPU vs GPU timings:
[`docs/parabricks-gpu-vs-cpu-benchmark.md`](docs/parabricks-gpu-vs-cpu-benchmark.md).
