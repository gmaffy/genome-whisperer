# genome-whisperer (v2.0.0)

A command-line toolkit for plant genomics written in Go, taking sequencing data from raw reads to ranked candidate genes and KASP/flanking markers.

```
reads ─► AlignReads ─► VariantCalling ─► VariantAnnotation ─► GoBSAseq ─► GeneSpace / MarkerDesignPipeline
         (+ BQSR)      (gVCFs → joint     (snpEff + PRGdb +    (QTLs)      (candidate genes / wobbled
                        VCF → filter)      descriptions =                   markers)
                                           "superVCF" table)
                       └────────────── CreateSuperVcf ──────────────┘
```

Every stage is an independent subcommand. Run any command standalone with your own files, or chain stages automatically through a standard data directory or config file.

---

## Command Overview

| Stage | Commands | Purpose |
|---|---|---|
| **Setup** | [`PrepareFastaFile`](#preparefastafile), [`CreateSnpEffDB`](#createsnpeffdb), [`GetProtPrgTopHits`](#getprotprgtophits) | Index genomes, build snpEff DBs, run PRGdb BLAST |
| **Alignment** | [`AlignReads`](#alignreads), [`BQSR`](#bqsr), [`ScanAlignments`](#scanalignments) | Align short/long reads, mark duplicates, BQSR, audit state |
| **Variant Calling** | [`VariantCalling`](#variantcalling), [`CreateGvcfs`](#creategvcfs), [`MergeGvcfs`](#mergegvcfs), [`HardFilterVCFs`](#hardfiltervcfs), [`GetVariantType`](#getvarianttype), [`CreateSuperVcf`](#createsupervcf) | Call, merge, hard-filter (resumable), or run calling + annotation end-to-end |
| **Annotation** | [`VariantAnnotation`](#variantannotation), [`RunSnpEff`](#runsnpeff), [`AddPrg`](#addprg), [`AddGeneDescriptions`](#addgenedescriptions) | Annotate VCFs (`INFO/ANN`), enrich with PRG hits & gene descriptions |
| **QTL & Candidates** | [`GoBSAseq`](#gobsaseq), [`GeneSpace`](#genespace), [`MarkerDesignPipeline`](#markerdesignpipeline) | BSA-seq QTL mapping, candidate gene ranking, marker flank design |
| **Pangenome** | [`GoPan`](#gopan) | Iterative mapping and assembly pangenome construction |
| **Utilities** | [`CreateTemplate`](#createtemplate), [`ScanWarehouse`](#scanwarehouse) | Generate `config.txt` template, inventory sequencing storage |

---

## Installation

Requires **Go 1.26+**.

```bash
git clone https://github.com/gmaffy/genome-whisperer.git
cd genome-whisperer
go build -o genome-whisperer .
# or:
go install github.com/gmaffy/genome-whisperer@latest
```

### External Tools

Each command checks its dependencies before starting and reports anything missing. Install only what you use:

| Stage | Required tools |
|---|---|
| Alignment | `samtools`, `gatk`, `java`, plus `bwa`, `bwa-mem2`, `bowtie2`, or `pbmm2` (+ `pbmarkdup`) |
| Variant calling | `gatk`, `bcftools`, `tabix`; DeepVariant adds `docker`; GLnexus adds `glnexus_cli`, `bgzip` |
| GPU variant calling (optional) | `docker`, `nvidia-smi`, NVIDIA Container Toolkit; a GPU with ≥16 GB and compute capability ≥7.5 |
| Annotation | `snpEff`, `java` (plus `bcftools` for multi-contig parallel scatter-gather on indexed VCFs) |
| PRG hits | `blastp` (BLAST+) and a PRGdb protein BLAST database |
| Marker design | `bcftools` |
| GoPan | `gffread`, `MAC2.0`, `megahit`, `masurca`, `seqtk`, `bedtools`, `bwa`, `bowtie2` |

### GPU acceleration (NVIDIA Parabricks)

Where the machine qualifies, these steps run on the GPU with
[Parabricks](https://docs.nvidia.com/clara/parabricks/get-started). Outputs are the same
files at the same paths as the CPU run, so resume, cleanup and merging work across both.

| Command | CPU step | GPU step |
|---|---|---|
| `CreateGvcfs`, `VariantCalling`, `CreateSuperVcf` | HaplotypeCaller / DeepVariant gVCFs, one job per chromosome | one `pbrun haplotypecaller --gvcf` / `pbrun deepvariant --gvcf` per sample, split back into the same per-chromosome gVCFs |
| `AlignReads` (short reads, `bwa-mem`/`bwa-mem2`; every route) | `bwa mem \| samtools sort` + `MarkDuplicates` | `pbrun fq2bam` → `<sample>.RGMD.bam`/`.cram` (no `sorted.bam`) |
| `AlignReads --bqsr`, `BQSR` | `BaseRecalibrator` + `ApplyBQSR` (+ QC pass) | `pbrun bqsr` + `pbrun applybqsr` (no second pass or plot) |
| `AlignReads --bqsr --bootstrap`, `BQSR --bootstrap` | HaplotypeCaller (scattered on large genomes) | one `pbrun haplotypecaller` over the genome |
| `AlignReads --data-dir` (long reads, `--preset HIFI`/`CCS`/`ISOSEQ`) | `pbmm2 align` → `sorted.bam` | `pbrun minimap2 --preset map-pbmm2` / `splice:hq` → the same `sorted.bam`; GATK MarkDuplicates follows either way |

`fq2bam` needs a classic BWA index (`ref.fa.bwt` etc.), which is built with `bwa index` when
missing and `bwa` is installed. Otherwise alignment stays on the CPU and BQSR still uses the GPU.
`GoBSAseq` and `GoPan` ignore `--gpu` for now and run on the CPU.

| Flag | Default | Meaning |
|---|---|---|
| `--gpu` | `off` | `auto`: use Parabricks when the machine qualifies, else CPU, and retry any failed GPU job on CPU. `on`: require it and never fall back |
| `--parabricks-version` | `4.8.0-1` | Container tag (`nvcr.io/nvidia/clara/clara-parabricks`) |
| `--num-gpus` | `1` | GPUs per job; jobs run in parallel across the GPUs |
| `--gpu-low-memory` | off | Force low-memory modes (automatic below 18 GB) |
| `--gpu-direct-cram` | off | `AlignReads --data-dir`: fq2bam writes `RGMD.cram` itself, skipping the BAM→CRAM step. Off by default because the CPU route writes CRAM 3.0 and Parabricks doesn't document its CRAM version |

References with a contig longer than 512 Mb, and the `HYBRID_PACBIO_ILLUMINA` DeepVariant
model, stay on the CPU. See `PARABRICKS_PLAN.md` for what is still to come.

---

## Quick-Start Workflows

### 1. Cohort reads → superVCF → ranked candidate genes
```bash
genome-whisperer PrepareFastaFile --reference genome.fa
genome-whisperer CreateSnpEffDB --config config.txt --species squash --annotation-version v1.1
genome-whisperer GetProtPrgTopHits --config config.txt --prg-db prgdb.fa --species squash --annotation-version v1.1
genome-whisperer AlignReads --config config.txt --bqsr --bootstrap
genome-whisperer CreateSuperVcf --config config.txt --species squash --ref-version v1.1 \
  --database squash_v1.1 --prg SQUASHV1.1_PRG_TOP_HITS.txt --gene-description-tsv desc.tsv
genome-whisperer GeneSpace --gff genes.gff3 -V <..._SUPER_VCF.tsv> --chrom Chr04 \
  --start 1200000 --stop 2400000 --res-lines R1,R2 --sus-lines S1,S2 \
  --prg SQUASHV1.1_PRG_TOP_HITS.txt --gene-description-tsv desc.tsv -o genespace
```

### 2. BSA-seq → QTLs → wobbled markers
```bash
genome-whisperer GoBSAseq --config config.txt -H ResParent -L SusParent -A ResBulk -B SusBulk -o bsa
genome-whisperer MarkerDesignPipeline -V <..._SUPER_VCF.tsv> --qtls bsa/<qtls>.xlsx \
  --res-lines R1,R2 --sus-lines S1,S2 --gvcf joint.vcf.gz --marker-db markers.xlsx \
  --crop Cmos --trait pc --reference genome.fa -o markers
```

---

## Input Modes & Shared Flags

Most pipeline commands accept inputs in one of three mutually exclusive modes:

1. **Data directory** (`--data-dir --species --ref-version`): auto-discovers samples and writes outputs alongside them:
   ```
   <data-dir>/<species>/<project>/<sample>/reference_genomes/<ref-version>/bams/
   <data-dir>/<species>/<project>/<sample>/reference_genomes/<ref-version>/{gatk_gvcfs|dv_gvcfs}/
   <data-dir>/<species>/MERGED_VCFs/<ref-version>/<caller>_<merger>/
   ```
2. **Config file** (`--config config.txt`): generated via `genome-whisperer CreateTemplate`. CLI flags override config values.
   ```text
   OutputDir: <path to output directory>
   Reference: <path to reference fasta file>
   gff: <path to gff file>
   proteins: <path to protein fasta file>
   cds: <path to cds fasta file>
   ReadPair: <forward reads> <reverse reads> <sample name> <library name>
   SingleEndReads: <reads> <sample name> <library name>
   bam: <path to bam/cram file>
   BSAseqBam: <path to bam/cram file> <HIGH_PARENT|LOW_PARENT|HIGH_BULK|LOW_BULK>
   VCF: <path to vcf file>
   gvcf: <path to gvcf file>
   ```
   *(For BSA-seq `ReadPair` lines, set the library name to `HIGH_PARENT`, `LOW_PARENT`, `HIGH_BULK`, or `LOW_BULK`.)*
3. **Inline flags**: pass `--bam`, `--reference`, `--out-dir`, etc. directly on the command line.

<details>
<summary><strong>Shared global flags (accepted by all commands; click to expand)</strong></summary>

| Flag | Default / Values | Description |
|---|---|---|
| `-r, --reference` | | Reference genome FASTA |
| `--ref-version` | | Reference genome version (e.g. `AD1.1`) |
| `-s, --species` | | Species name |
| `-g, --genomes-dir` | | Directory of prepared reference genomes |
| `-c, --config` | | Config file path |
| `-d, --data-dir` | | Root of the standard data directory |
| `-b, --bam` | | BAM/CRAM file (repeatable) |
| `-o, --out-dir` | | Output directory |
| `-l, --log` | | Run log file |
| `-t, --threads` | `4` | Threads per job |
| `-v, --verbose` | | Stream external tool output |
| `--alignment-fmt` | `bam` (`bam`, `cram`) | Alignment output format |
| `--aligner` | `bwa-mem2` (`bwa-mem`, `bowtie2`, `pbmm2`) | Read aligner |
| `--preset` | `HIFI` (`SUBREAD`, `CCS`, `ISOSEQ`, `UNROLLED`) | `pbmm2` preset |
| `-k, --known-sites`, `--bootstrap` | | BQSR known-sites VCF(s) / bootstrap them |
| `--caller` | `gatk` (`deepvariant`) | Variant caller |
| `--merger` | `gatk` (`glnexus`) | gVCF merger |
| `--model-type` | `WGS` (`WES`, `PACBIO`, `ONT_R104`, `HYBRID_PACBIO_ILLUMINA`) | DeepVariant model |
| `--deepvariant-version` | `1.10.0` | DeepVariant container tag |
| `--merge-jobs`, `--local-work-dir`, `--no-merging` | | Joint-genotyping concurrency, scratch dir, stop after gVCFs |
| `--database` | | snpEff database name |
| `--canonical` | `false` | Report canonical transcripts only in snpEff (`-canon`) |
| `--no-snpeff-stats` | `false` | Skip snpEff HTML summary stats (`-noStats`) |
| `--up-down-stream-len` | `0` (snpEff default) | Upstream/downstream interval length in bp (`-ud`) |
| `--bsaseq` | `false` | Also export `AD`, `DP`, `GQ` columns (for BSA-seq) |
| `--gff`, `--protein`, `--annotation-version` | | Genome annotation inputs |
| `--gene-description-tsv` | | `gene_id<TAB>description` file |
| `--prg` | | PRG top-hits table from `GetProtPrgTopHits` |
| `--gatk-log-level` | `INFO` (`DEBUG`, `WARNING`, `ERROR`) | GATK log verbosity |
| `--quick`, `--skip-verification` | | Header-only checks / skip input checks |

</details>

Run `genome-whisperer <Command> --help` for full per-command flag lists and examples.

---

## Command Reference

### Setup

#### `PrepareFastaFile`
Indexes a plain or bgzipped FASTA with `samtools`, writes the GATK `.dict`, and builds the aligner index.
```bash
genome-whisperer PrepareFastaFile --reference genome.fa --aligner bwa-mem2
```

#### `CreateSnpEffDB`
Builds a custom snpEff database from a genome FASTA, GFF3, protein FASTA, and CDS FASTA (inline or via `--config`).
```bash
genome-whisperer CreateSnpEffDB --reference genome.fa --gff genes.gff3 \
  --protein proteins.fa --cds cds.fa --species squash --annotation-version v1.1
```

#### `GetProtPrgTopHits`
Streams `blastp` against PRGdb and retains only the best hit per protein (highest bitscore) without writing the raw BLAST table. Output: `<SPECIES><VERSION>_PRG_TOP_HITS.txt`.
```bash
genome-whisperer GetProtPrgTopHits --protein proteins.fa --prg-db prgdb.fa \
  --species squash --annotation-version v1.1 --threads 16
```
Key flags: `--prg-db`, `--evalue` (`1e-9`), `--max-target-seqs` (`0`, uncapped).

---

### Alignment

#### `AlignReads`
Aligns short (`bwa-mem`, `bwa-mem2`, `bowtie2`) or long (`pbmm2`) reads, marks duplicates, and optionally runs BQSR. Outputs BAM or CRAM.
```bash
# Paired-end inline
genome-whisperer AlignReads -1 R1.fq.gz -2 R2.fq.gz --sample S1 --library L1 \
  --reference genome.fa --out-dir aln --aligner bwa-mem2 --bqsr --bootstrap

# Long reads
genome-whisperer AlignReads --single-end hifi.fq.gz --sample S1 --library L1 \
  --reference genome.fa --out-dir aln --aligner pbmm2 --preset HIFI

# Config or data directory
genome-whisperer AlignReads --config config.txt
genome-whisperer AlignReads --data-dir /data --species squash --ref-version v1.1 --genomes-dir /genomes
```

#### `BQSR`
Runs GATK `BaseRecalibrator` and `ApplyBQSR` on duplicate-marked BAMs (bootstrapping known sites when `--known-sites` is omitted).
```bash
genome-whisperer BQSR --bam S1.rgmd.bam --reference genome.fa --known-sites known.vcf.gz
```

#### `ScanAlignments`
Audits alignment state for every sample under `--data-dir` without modifying files, reporting `COMPLETE`, `CLEANUP`, `RESUME`, `ALIGN`, `AMBIGUOUS`, or `ERROR` using the same planner as `AlignReads`.
```bash
genome-whisperer ScanAlignments --data-dir /data --species squash --ref-version v1.1 --genomes-dir /genomes
```

---

### Variant Calling & Filtering

#### `VariantCalling`
Runs per-chromosome gVCFs → joint genotyping → concatenation → hard filtering. Valid existing outputs are skipped automatically so interrupted runs resume cleanly. Outputs are separated by `<caller>_<merger>` (`gatk_gatk`, `gatk_glnexus`, `dv_glnexus`).
```bash
# Data directory (GATK)
genome-whisperer VariantCalling --data-dir /data --species cotton --ref-version AD1.1 \
  --genomes-dir /genomes --threads 8

# Long reads (DeepVariant + GLnexus)
genome-whisperer VariantCalling --data-dir /data --species cotton --ref-version AD1.1 \
  --caller deepvariant --merger glnexus --model-type PACBIO
```
Key flags: `--bqsr` (`true`), `--no-merging`, `--no-hard-filter`, `--light-filtering`, `--min-gq` (`20`), and per-metric SNP/INDEL filter thresholds (`--min-qd-*`, `--min-qual-*`, `--max-fs-*`, `--max-sor-*`, `--min-mq-snp`, `--min-mqranksum-snp`, `--min-readposranksum-*`).

#### `CreateGvcfs` / `MergeGvcfs`
Run only the gVCF-calling or joint-genotyping stage of `VariantCalling`.
```bash
genome-whisperer CreateGvcfs --data-dir /data --species cotton --ref-version AD1.1 --genomes-dir /genomes
genome-whisperer MergeGvcfs --gvcf s1.g.vcf.gz --gvcf s2.g.vcf.gz --reference ref.fa \
  --out-dir vcfs --species cotton --ref-version AD1.1 --merger glnexus
```

#### `HardFilterVCFs` / `GetVariantType`
`HardFilterVCFs` applies fast parallel streaming SNP/INDEL hard filters; `GetVariantType` subsets a VCF to one variant class (`SNP`, `INDEL`, `MNP`, `MIXED`).
```bash
genome-whisperer HardFilterVCFs -V joint.vcf.gz
genome-whisperer GetVariantType -V joint.vcf.gz --variant-type SNP
```

#### `CreateSuperVcf`
End-to-end `VariantCalling` + `VariantAnnotation` in one command (accepts `--bqsr`, `--light-filtering`, `--min-gq`, `--bsaseq`, `--canonical`, `--no-snpeff-stats`, `--up-down-stream-len`).
```bash
genome-whisperer CreateSuperVcf --data-dir /data --species squash --ref-version v1.1 \
  --genomes-dir /genomes --database squash_v1.1 --prg SQUASHV1.1_PRG_TOP_HITS.txt \
  --gene-description-tsv desc.tsv
```

---

### Annotation

#### `VariantAnnotation`
Annotates VCFs with snpEff (parallel per-chromosome scatter-gather when indexed, standard VCF 4.2+ `INFO/ANN` parsing with legacy `INFO/EFF` fallback), streams directly to TSV, and enriches with PRGdb hits and gene descriptions to write `<input>…_SUPER_VCF.tsv`.
```bash
genome-whisperer VariantAnnotation -V joint.filtered.vcf.gz --database squash_v1.1 \
  --prg SQUASHV1.1_PRG_TOP_HITS.txt --gene-description-tsv desc.tsv
```
**superVCF columns:**
- Site: `CHROM POS REF ALT QUAL TYPE`
- Samples: `<sample>.GT` (plus `.AD .DP .GQ` with `--bsaseq`)
- snpEff: `SNPEFF_ALLELE SNPEFF_EFFECT SNPEff_IMPACT SNPEFF_FUNCTIONAL_CLASS SNPEFF_CODON_CHANGE SNPEFF_AMINO_ACID_CHANGE SNPEFF_GENE_NAME … SNPEFF_TRANSCRIPT_ID …`
- Enrichment: `PercIdent MATCH_LEN/QLEN Eval Description` (missing values are `NA`)

#### `RunSnpEff` / `AddPrg` / `AddGeneDescriptions`
Run individual annotation stages on existing VCFs or snpEff TSV tables.
```bash
genome-whisperer RunSnpEff -V joint.vcf.gz --database squash_v1.1 --canonical
genome-whisperer AddPrg -V joint.snpEff_EFF.tsv --prg SQUASHV1.1_PRG_TOP_HITS.txt
genome-whisperer AddGeneDescriptions -V joint.snpEff_EFF.tsv --gene-description-tsv desc.tsv
```

---

### QTL Mapping, Candidate Genes & Markers

#### `GoBSAseq`
Bulk segregant analysis supporting two bulks (`-A -B`), two bulks + parents (`-H -L -A -B`), or one bulk + parents from reads, BAMs (`--config`), or VCF.
```bash
genome-whisperer GoBSAseq -V cohort.vcf.gz -H ResParent -L SusParent -A ResBulk -B SusBulk \
  -n 20 -m 20 -p F2 -o bsa_out
```
Key flags: `-H/-L` (parents), `-A/-B` (bulks), `-n/-m` (bulk sizes, default `20`), `-p/--pop-structure` (`F2`, `BC`, `RIL`), `--min-{high,low}-parent-depth` (`5`), `--min-{high,low}-bulk-depth` (`40`), `--rep` (`10000`), `-w/--window-size` (`2000000`), `--window-step` (`10000`), `--smooth`, `-i/--interactive`.

#### `GeneSpace`
Ranks candidate genes inside a QTL window for **diploid** populations on two independent axes:
- **Variant score (0–4):** most damaging concordant variant (dominant or recessive split between `--res-lines` and `--sus-lines` clearing `--min-concordance`), with gene-aware (`SNPEFF_GENE_NAME`/`SNPEFF_TRANSCRIPT_ID`) and multiallelic (`SNPEFF_ALLELE`) attribution across both `INFO/ANN` SO and legacy `EFF` annotations.
- **Function score (0–3):** bidirectional PRGdb BLAST quality (`identity >= 40%`, `query cov >= 60%`, `subj cov >= 50%`, `len >= 150 aa`, `E <= 1e-10`) plus trait-profile description and Pfam/InterPro domain matching (`--gene-description-tsv`).
- **Tiers:** **A** lead candidate (`Variant >= 3` & `Function >= 2`) · **B** strong · **C** plausible · **D** positional only.

```bash
genome-whisperer GeneSpace --gff genes.gff3 -V cohort_SUPER_VCF.tsv \
  --chrom Chr04 --start 1200000 --stop 2400000 \
  --res-lines R1,R2,R3 --sus-lines S1,S2 \
  --prg SQUASHV1.1_PRG_TOP_HITS.txt --gene-description-tsv desc.tsv -o genespace
```
Key flags: `-V/--variant`, `--chrom`, `--start`, `-e/--stop`, `--res-lines`, `-u/--sus-lines`, `--trait` (`disease-resistance`), `--min-concordance` (`0.9`), `--promoter-length` (`2000`), `--prg`, `--gene-description-tsv`. Plain and `.gz` inputs are supported.

**Outputs:**
- `GeneSpace_<chrom>_<start>-<stop>.xlsx` with three sheets:
  1. `GeneSpace` — ranked gene summary (`Chrom`, `Start`, `Stop`, `Top variant POS`, `Resistant allele`, `Top concordant effect`, `AA change`, PRG stats, tier colours).
  2. `Concordant Variants` — all qualifying concordant variants ordered by candidate priority, with colour-coded diploid R/S genotypes (REF light blue, het orange, ALT yellow, missing gray).
  3. `Legend` — tier rules, scoring thresholds, and genotype colour key.
- `GeneSpace_<chrom>_<start>-<stop>.tsv` — companion tab-separated summary table.

See [`gene_space_review.md`](gene_space_review.md) for scoring background.

#### `MarkerDesignPipeline`
Slices a superVCF table for each QTL (± `--flank-size`) in `--qtls`, names sites from `--marker-db`, simplifies genotypes to 1-letter IUPAC/indel codes, separates `RES_NOT_SUS` and `SUS_NOT_RES` splits, and adds 50 bp flanking sequences wobbled with all variants in `--gvcf`. Writes per-QTL `.tsv` and colour-coded `.xlsx` files.
```bash
genome-whisperer MarkerDesignPipeline -V cohort_SUPER_VCF.tsv --qtls qtls.xlsx \
  --res-lines R1,R2 --sus-lines S1,S2 --gvcf joint.vcf.gz --marker-db markers.xlsx \
  --crop Cmos --trait pc --reference genome.fa -o markers
```

---

### Pangenome & Utilities

#### `GoPan`
Iterative mapping-and-assembly pangenome builder (`--assembler`: `mac`, `megahit`, `masurca`). Requires `--config`.
```bash
genome-whisperer GoPan --config config.txt --assembler mac
```

#### `CreateTemplate`
Writes a ready-to-fill `config.txt` template into the current directory.

#### `ScanWarehouse`
Inventories sequencing storage across one or more `--mounts` and writes an NDJSON report.
```bash
genome-whisperer ScanWarehouse --mounts /mnt/nas1 --mounts /mnt/nas2 \
  --report warehouse.ndjson --validate alignments
```
Key flags: `--mounts` (repeatable), `--report`, `--validate` (`none`, `alignments`, `all`), `--scan-workers` (`16`), `--emit-batch-seqids`.

---

## Development

```bash
go build ./...
go vet ./...
go test ./...
```

| Package | Contents |
|---|---|
| `cmd/` | Cobra CLI commands and shared flags (`root.go`) |
| `alignment/`, `alignmentdir/` | Short/long-read alignment, BQSR, data-directory planner & scanner |
| `variants/` | gVCF creation, GenomicsDB/GLnexus merging, streaming hard filtering |
| `annotation/` | snpEff scatter-gather, `INFO/ANN` parsing, PRG BLAST, superVCF enrichment |
| `bsaseq/` | BSA-seq QTL detection |
| `genespace/` | Candidate gene ranking, trait profiles, Excel/TSV reporting |
| `markerdesign/` | QTL slicing, genotype simplification, wobbled flanking primer design |
| `pangenome/` | GoPan iterative assembly |
| `warehouse/` | Sequencing storage inventory |
| `utils/` | Config parsing, BGZF/tabix/VCF-to-TSV streaming, dependency checks, progress/logging |

Architecture notes: [`docs/architecture.html`](docs/architecture.html).
