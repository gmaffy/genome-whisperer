# Audit: `CreateSuperVcf` Module

Scope audited:
- CLI command: [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go) (plus shared helpers in [cmd/CreateGvcfs.go](cmd/CreateGvcfs.go), [cmd/root.go](cmd/root.go), and sibling caller [cmd/VariantAnnotation.go](cmd/VariantAnnotation.go))
- Pipeline handoff: [variants/runPipeline.go](variants/runPipeline.go)
- Annotation / SuperVCF builder: [annotation/annotation.go](annotation/annotation.go)

---

## 1. Critical / High Severity

### 1.1 Late failure on `--prg`, `--gene-description-tsv`, and `--database` (plus doc/behavior mismatch)
- **Doc mismatch:** [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L28) states `Adds gene descriptions (--gene-description-tsv) and PRG BLAST hits (--prg) when given`, implying `--prg` is optional. In reality, [annotation/annotation.go](annotation/annotation.go#L939-L945) unconditionally calls `os.Open(prgBlastFile)` and fails if `--prg` is empty.
- **Hours of wasted compute:** [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L41-L136) does not check whether `--prg` or `--gene-description-tsv` is readable/valid or whether the snpEff database `db` is installed/built before launching `variants.RunPipeline(opts)`. Even inside [annotation/annotation.go](annotation/annotation.go#L931-L945), `RunSnpEff` executes *before* `prgBlastFile` is opened. A missing or mistyped `--prg` crashes only after gVCF calling, joint genotyping, hard filtering, and snpEff have all finished.

### 1.2 Missing `gatk` dependency check when `--caller deepvariant`
- [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L102-L119) only adds `"gatk"` to `deps` in the `case "gatk":` branch.
- However, [annotation/annotation.go](annotation/annotation.go#L139-L144) unconditionally invokes `gatk VariantsToTable`. A DeepVariant + GLnexus run on a machine without `gatk` on `PATH` passes preflight checks and crashes at the very end.

### 1.3 Out-of-bounds panic when parsing PRG BLAST file
- [annotation/annotation.go](annotation/annotation.go#L1013-L1024) (and duplicated in `AddPrg` at [annotation/annotation.go](annotation/annotation.go#L624-L635)) checks:
  ```go
  if qseqIdx >= len(fields) || lengthIdx >= len(fields) || qlenIdx >= len(fields) {
      continue
  }
  ```
  It omits `percIdentIdx` and `evalIdx`. In the standard PRG table ([annotation/prgBlast.go](annotation/prgBlast.go#L36)), `Eval` is column 12 (`evalIdx = 12`), so any truncated row with 6–12 columns passes the guard and panics with `index out of range`.

### 1.4 Unchecked scan/write/flush errors -> silent output truncation
- In [annotation/annotation.go](annotation/annotation.go#L1010-L1196):
  - `scanner.Err()` on `prgFile` ([L1010-L1025](annotation/annotation.go#L1010-L1025)) and `innerScanner.Err()` on `snpEffTsv` ([L1086-L1098](annotation/annotation.go#L1086-L1098)) are never checked.
  - Worse, `splitEffColumns` ([L215](annotation/annotation.go#L215)) sets a **100 MB** scanner buffer while `CreateSuperVcf` ([L1052](annotation/annotation.go#L1052)) sets a **10 MB** buffer. Any wide cohort row exceeding 10 MB triggers `bufio.ErrTooLong` and **silently truncates** the SuperVCF while returning `nil`.
  - Return errors from `writer.WriteString` ([L1164](annotation/annotation.go#L1164), [L1191](annotation/annotation.go#L1191)), `writer.Flush()` ([L1196](annotation/annotation.go#L1196)), and `out.Close()` ([L1160](annotation/annotation.go#L1160)) are all ignored — a disk-full failure still reports `"Super VCF(s) created"`.

### 1.5 Unbounded memory usage (OOM on real cohorts)
- [annotation/annotation.go](annotation/annotation.go#L1081-L1098) (and `AddDescriptions` / `AddPrg`) reads the **entire** variant TSV into `var allRows [][]string` in RAM solely to decide whether PRG/description IDs match `SNPEFF_GENE_NAME` or `SNPEFF_TRANSCRIPT_ID`.
- For a multi-million-variant, multi-sample cohort (especially with `--bsaseq` adding 4 columns per sample), `[][]string` overhead easily reaches tens of GB and OOM-kills. A two-pass stream over `snpEffTsvFile` (Pass 1: detect columns; Pass 2: stream row-by-row to writer) achieves O(1) memory.

---

## 2. Data Integrity & Biological Correctness

### 2.1 Missing PRG hits default `Eval` to `"0"`
- [annotation/annotation.go](annotation/annotation.go#L1170-L1172) (and `AddPrg` at [L804-L806](annotation/annotation.go#L804-L806)) fills rows with no PRG hit as `percIdent = "0"`, `qlenMatchLen = "0"`, `eval = "0"`.
- In BLAST, `Eval = 0` represents the **strongest possible statistical hit**. Any downstream filter such as `Eval <= 1e-10` treats every non-PRG gene as a perfect match. Missing PRG values should be `"NA"` (matching `Description`).

### 2.2 `QLEN/MATCH_LEN` header is inverted relative to cell values
- [annotation/annotation.go](annotation/annotation.go#L1018) writes `fields[lengthIdx] + "/" + fields[qlenIdx]` (`MATCH_LEN/QLEN`), while [L1164](annotation/annotation.go#L1164) labels the header `QLEN/MATCH_LEN` (same bug in `AddPrg` at [L629](annotation/annotation.go#L629) / [L798](annotation/annotation.go#L798)).

### 2.3 SnpEff `-o gatk` `EFF` field mapping shifts `Exon_Rank` into `ERRORS`
- SnpEff `-o gatk` emits:
  `Effect(Effect_Impact|Functional_Class|Codon_Change|Amino_Acid_Change|Gene_Name|Gene_BioType|Coding|Transcript|Exon_Rank[|ERRORS|WARNINGS])`
- `parseEffColumn` ([annotation/annotation.go](annotation/annotation.go#L191-L195)) omits `Exon_Rank`, so index 8 (`Exon_Rank`) is written into `ERRORS`, index 9 (`ERRORS`) into `WARNINGS`, and index 10 (`WARNINGS`) is dropped.
- `parseEffColumn` also extracts only the first `Effect(...)` entry in multi-effect comma-separated `EFF` strings, silently discarding secondary transcripts/alleles.

### 2.4 Gene vs. transcript column matching heuristic can pick the wrong ID column
- [annotation/annotation.go](annotation/annotation.go#L1126-L1153) evaluates `case prgGeneOverlap > 0:` before `case prgTransOverlap > 0:` (and similarly for `desc`). A single incidental match on `SNPEFF_GENE_NAME` (or an empty string `""` from intergenic rows if `prgMap`/`geneDesc` contains an empty key) overrides thousands of transcript matches. It should exclude `""` and select the column with the *larger* overlap count.
- Zero overlap returns a hard error, which also breaks valid targeted/small VCFs (or VCFs with 0 passing variants) that legitimately contain no PRG-hit genes.

### 2.5 Duplicate PRG rows keep the last (usually worst) hit
- [annotation/annotation.go](annotation/annotation.go#L1020) unconditionally overwrites `prgMap[qseqID]`. If a raw multi-hit BLAST file (sorted best-to-worst) is passed, this retains the worst hit instead of the lowest `Eval` (compare [genespace/genespace.go](genespace/genespace.go#L255)).

---

## 3. CLI Flag & Configuration Gaps

### 3.1 Missing `--bqsr` flag
- Unlike [cmd/CreateGvcfs.go](cmd/CreateGvcfs.go#L201) and [cmd/VariantCalling.go](cmd/VariantCalling.go#L227), `CreateSuperVcf` never registers `--bqsr` or sets `opts.NoBqsr`. In `--data-dir` mode, it cannot be run on RGMD-only alignments (`--bqsr=false`).

### 3.2 `--merger` not validated for `--caller gatk`
- [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L103-L116) does not validate `opts.Merger` when `opts.Caller == "gatk"` (unlike [cmd/VariantCalling.go](cmd/VariantCalling.go#L189-L195)). A typo such as `--merger glnexs` runs all of `CreateGvcfs` before failing in `MergeGvcfs`. Caller and merger checks are also case-sensitive here whereas `variants` normalises them with `strings.ToLower`.

### 3.3 `--config` ignores `Version:` and breaks with `--genomes-dir`
- [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L73-L90) never applies `cfg.Version` to `opts.RefVer`, even though [utils/utils.go](utils/utils.go#L120-L121) parses `Version:`.
- `variantOptions(cmd)` ([cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L42)) resolves `--genomes-dir` ([cmd/CreateGvcfs.go](cmd/CreateGvcfs.go#L112-L118)) *before* `utils.ReadConfig(configFile)` runs at line 74. Combining `--config` (supplying `Species:`/`Version:`) with `--genomes-dir` fails because `species` is still empty during resolution.

### 3.4 `--no-merging` footgun
- `--no-merging` is a global persistent flag ([cmd/root.go](cmd/root.go#L109)) read into `opts.NoMerging`. Passing it to `CreateSuperVcf` executes all of Stage 1, returns `"", nil` from `RunPipeline`, and then errors at [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L126-L128) with `"no VCF was produced, nothing to annotate"`. It should be rejected up front.

### 3.5 Duplicated filter defaults
- [cmd/CreateSuperVcf.go](cmd/CreateSuperVcf.go#L93-L98) manually duplicates `utils.HardFilterConfig` instead of calling `variants.DefaultHardFilterConfig()` ([variants/fastfilter.go](variants/fastfilter.go#L26-L41)).

---

## 4. Performance, Storage, Security & Environment Fragility

### 4.1 Regex compiled twice per variant row
- `parseEffColumn` ([annotation/annotation.go](annotation/annotation.go#L178-L185)) calls `regexp.MustCompile` twice on **every row** (20M regex compilations for 10M variants). Parsing `(` and `)` with `strings.IndexByte` is simpler, allocation-free, and orders of magnitude faster.

### 4.2 Shell injection, unquoted paths, and broken `checkSnpEffDB` exit handling
- [annotation/annotation.go](annotation/annotation.go#L21-L22), [L129](annotation/annotation.go#L129), and [L139-L141](annotation/annotation.go#L139-L141) interpolate unquoted paths and `db` directly into `bash -c` strings. Any space or metacharacter in a path or DB name breaks execution or permits shell injection.
- In `checkSnpEffDB` ([annotation/annotation.go](annotation/annotation.go#L21-L40)), `snpEff databases | grep "%s" | awk '{print $1}'` runs without `set -o pipefail`, so `awk` always exits `0` — making the `ExitCode() == 1` branch dead code and masking Java/`snpEff` crashes as "database not found". It also runs `snpEff databases` without `-c <configPath>`, uses regex `grep`, and never checks `snpEffectPredictor.bin` (unlike `dbIsBuilt` in [annotation/createSnpEffDb.go](annotation/createSnpEffDb.go#L35-L38)).

### 4.3 Fragile `snpEff.config` resolution
- `RunSnpEff` ([annotation/annotation.go](annotation/annotation.go#L70-L83)) derives `snpEff.config` from `filepath.Dir(filepath.Dir(snEffPath))` without resolving symlinks (`filepath.EvalSymlinks`). On Bioconda/Homebrew installs where `<env>/bin/snpEff` symlinks into `<env>/share/snpeff-<ver>/snpEff`, `os.Stat(configPath)` fails.

### 4.4 Path corruption in `splitEffColumns` & strict description file parsing
- `splitEffColumns` ([annotation/annotation.go](annotation/annotation.go#L246)) uses `strings.Replace(effFile, ".tsv", "_EFF.tsv", 1)`, which corrupts any parent directory name containing `.tsv` instead of trimming the suffix (`strings.TrimSuffix`).
- `readGeneDescriptions` ([annotation/annotation.go](annotation/annotation.go#L895-L901)) aborts on any blank/trailing newline (`len(fields) < 2`), does not `TrimSpace`, and does not reject an empty file up front.

### 4.5 Disk amplification, CWD pollution, and lack of atomicity/resume
- Every run leaves four large uncompressed copies on disk (`.snpEff.vcf`, `.snpEff.tsv`, `.snpEff_EFF.tsv`, `_SUPER_VCF.tsv`) and writes `snpEff_genes.txt` + `snpEff_summary.html` into the current working directory (no `-stats` flag).
- Unlike the `variants` package, the annotation stage writes directly to final paths (no `.tmp` + atomic rename) and has no up-to-date reuse check.

---

## 5. Consistency, Maintainability & Testing

- **Column naming inconsistency:** `AddDescriptions` writes `GENE_DESC` ([annotation/annotation.go](annotation/annotation.go#L518)), `CreateSuperVcf` writes `Description` ([L1164](annotation/annotation.go#L1164)), and `splitEffColumns` writes mixed-case `SNPEff_IMPACT` ([L238](annotation/annotation.go#L238)) (keep compatibility in mind before renaming `SNPEff_IMPACT`, though `genespace` matches it case-insensitively).
- **Sibling caller [cmd/VariantAnnotation.go](cmd/VariantAnnotation.go#L27-L78):** uses `Run` instead of `RunE` (exits `0` on failure), skips `utils.CheckDeps`, and does not validate `--prg` or `--gene-description-tsv` before calling `annotation.CreateSuperVcf`.
- **Code hygiene:** non-idiomatic `(error, []string)` return order across [annotation/annotation.go](annotation/annotation.go); dead `inputDetection` function ([L832-L881](annotation/annotation.go#L832-L881)); duplicated PRG/description/`VariantsToTable`/`snpEffPaths` blocks; `defer ...Close()` inside `for` loops ([L1047](annotation/annotation.go#L1047), [L1160](annotation/annotation.go#L1160)).
- **Zero unit tests:** There is no `annotation/annotation_test.go`, and [cmd/flags_test.go](cmd/flags_test.go) does not test `CreateSuperVcf` flag wiring or validation.

---

## Recommended Fix Order

1. **Fail-fast preflight in `cmd/CreateSuperVcf.go`:** validate `--database` (including snpEff DB presence/build), `--prg` (either make truly optional or validate non-empty + readable up front), `--gene-description-tsv` (readable/valid), `--merger`, `--no-merging`, always include `"gatk"` in `deps`, add `--bqsr`, read `--config` before resolving `--genomes-dir` (and honour `cfg.Version`), and use `variants.DefaultHardFilterConfig()`.
2. **Fix correctness & crashes in `annotation/annotation.go`:** bounds-check all PRG indices, check all `scanner.Err()` / `WriteString` / `Flush` / `Close` errors, change missing PRG `Eval` from `"0"` to `"NA"`, reconcile `QLEN/MATCH_LEN` header vs value, fix `Exon_Rank` offset in `parseEffColumn`, keep best `Eval` on duplicate PRG keys, fix gene-vs-transcript overlap selection, and fix `strings.TrimSuffix` in `splitEffColumns`.
3. **Eliminate OOM & bottlenecks:** replace `allRows [][]string` with a 2-pass streaming implementation, replace per-row `regexp.MustCompile` with `strings.IndexByte`, replace `bash -c` calls with direct `exec.Command`, write atomically via `.tmp` + rename, and route `-stats` beside the VCF.
4. **Add tests:** add `annotation/annotation_test.go` covering `parseEffColumn`, `splitEffColumns`, PRG/description loading (short rows, blank lines, duplicate hits, overlap selection, streaming), and CLI preflight tests for `CreateSuperVcf`.
