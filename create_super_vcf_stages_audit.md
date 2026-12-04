# `CreateSuperVcf` Stage-by-Stage Audit & Ratings

Ratings are on a **1–10** scale and reflect the current codebase (after fixes 1.1–1.4).

## Summary Scorecard

| Stage | Biological Correctness | Code Cleanness | Accuracy | Speed | Overall |
|---|---|---|---|---|---|
| **1. Variant calling** (`CreateGvcfs` + `MergeGvcfs`) | **8.5** | **8.0** | **8.5** | **8.0** | **8.3** |
| **2. Hard filtering** (`fastfilter.go`) | **9.0** | **9.0** | **9.0** | **9.5** | **9.1** |
| **3. Annotation** (`RunSnpEff` + `VariantsToTable`) | **6.5** | **4.5** | **6.0** | **5.0** | **5.5** |
| **4. Splitting `EFF` field** (`splitEffColumns` / `parseEffColumn`) | **5.0** | **5.0** | **6.0** | **3.5** | **4.9** |
| **5. Appending PRG fields** (`readPrgBlastFile` / `annotateSuperVcfFile`) | **4.5** | **5.5** | **6.5** | **3.0** | **4.9** |
| **6. Appending functional descriptions** (`readGeneDescriptions` / `annotateSuperVcfFile`) | **7.0** | **5.5** | **7.0** | **3.0** | **5.6** |

> **Summary:** Stages 1–2 (`variants/`) are production-grade—parallel, memory-aware, resume-safe, and well tested. Stages 3–6 (`annotation/`) are the main bottleneck in speed, memory, biological accuracy, and maintainability.

---

## Stage 1: Variant Calling

Files: [variants/createGvcfs.go](variants/createGvcfs.go), [variants/mergeGVCFs.go](variants/mergeGVCFs.go)

- **Biological Correctness (8.5/10):** Follows GATK Best Practices (`HaplotypeCaller -ERC GVCF` → `GenomicsDBImport` → `GenotypeGVCFs`) and DeepVariant + GLnexus properly; avoids BQSR on long reads (`*lr`), promotes `MT`/`Pltd`, enforces reference-dictionary contig order (`dictOrderViolation` + `bcftools sort`), and verifies full sample-set coverage via `ExpectedSamples`.
  - *Gaps:* Always diploid (no ploidy setting for polyploid crops or haploid `MT`/`Pltd`); hardcodes a top-21-by-length chromosome split ([variants/createGvcfs.go](variants/createGvcfs.go#L920)); `CreateSuperVcf` lacks `--bqsr` so short-read RGMD-only cohorts cannot run in `--data-dir` mode.
- **Code Cleanness (8.0/10):** Clear architecture, strong comments, solid unit tests (`discover_test.go`, `merge_test.go`, `dictorder_test.go`, `paths_test.go`). Minor warts: unquoted `fmt.Sprintf` shell commands, and `docker run` omits `--rm` / `--user` ([variants/createGvcfs.go](variants/createGvcfs.go#L1002)).
- **Accuracy (8.5/10):** Strong integrity and resume logic (gVCF validation, SHA-256 `gdbFingerprint`, sample-name verification). *Caveat:* if a chromosome group fails to merge, `MergeGvcfs` warns and still concatenates an **incomplete** cohort VCF ([variants/mergeGVCFs.go](variants/mergeGVCFs.go#L823-L826)). Under `CreateSuperVcf` this partial VCF is then annotated and reported as success — see Addendum A1; this caveat arguably warrants a lower score than 8.5.
- **Speed (8.0/10):** Good CPU/RAM budgeting (`mergeJobs` reads `/proc/meminfo`, clamps JVM heaps via `gatkMergeHeaps`, uses `LocalWorkDir` for GenomicsDB/GLnexus random I/O, skips valid outputs). *Drag:* `HaplotypeCaller` doesn't pass `--native-pair-hmm-threads`, `gatk MergeVcfs` is single-threaded Java (much slower than `bcftools concat --naive`), and GLnexus writes `.bcf` to `JointVcfDir` (potentially NAS).

---

## Stage 2: Hard Filtering

Files: [variants/fastfilter.go](variants/fastfilter.go), [variants/bgzfwriter.go](variants/bgzfwriter.go), [variants/tabix.go](variants/tabix.go)

- **Biological Correctness (9.0/10):** Implements separate GATK SNP and INDEL/MNP thresholds with exact GATK missing/NaN-passes semantics, supports `--light-filtering`, switches to a sensible DeepVariant profile (`FILTER`, `QUAL`, any-sample `GQ >= minGQ`), properly handles `*`, `<NON_REF>`, and symbolic SVs, and falls back to `.csi` for >536.8 Mb chromosomes.
  - *Minor nuances:* DeepVariant `anySampleGQAtLeast` can pass a site on a high-GQ `0/0` sample rather than an ALT-carrying sample; mixed SNP+INDEL multiallelic sites use INDEL rules; rejected records in `.lowqual.vcf.gz` don't annotate the `FILTER` column with the failure tag.
- **Code Cleanness (9.0/10):** Cleanest code in the repo—zero-copy byte parsing, content-stamped provenance headers (`##GenomeWhispererHardFilter=...`), well-structured worker pipeline, and thorough tests ([variants/filter_test.go](variants/filter_test.go)). Only missing `.tmp` + atomic rename on output files.
- **Accuracy (9.0/10):** Deterministic ordering via `pending[seq]` re-sequencer, content-based staleness checks (threshold or cohort changes invalidate reuse), and single-pass `.tbi`/`.csi` indexing.
- **Speed (9.5/10):** Parallel BGZF decompression, `sync.Pool` 8 MB line-batch arenas, parallel `GOMAXPROCS` evaluation, parallel BGZF compression, and single-pass in-memory Tabix indexing. Fast enough that filtering is practically free compared to GATK `VariantFiltration`.

---

## Stage 3: Annotation (`snpEff` + `gatk VariantsToTable`)

File: [annotation/annotation.go](annotation/annotation.go#L28-L167)

- **Biological Correctness (6.5/10):** Runs `snpEff` and extracts `CHROM/POS/REF/ALT/QUAL/TYPE/GT` (+ `AD/DP/GQ` for `--bsaseq`) via `gatk VariantsToTable`. Uses legacy `-o gatk` `EFF` format instead of modern `ANN`, leaves multi-allelic sites unsplit on single rows, and dumps `snpEff_genes.txt`/`snpEff_summary.html` into CWD (no `-stats` flag).
- **Code Cleanness (4.5/10):** Unquoted `bash -c` command interpolation (injection/space bugs); `checkSnpEffDB` uses `snpEff databases | grep "%s" | awk` without `pipefail` (dead exit-code branch, regex `grep`, masks Java crashes, doesn't pass `-c configPath` or check `dbIsBuilt`); `snpEff.config` lookup breaks on symlinked/Bioconda installs (no `filepath.EvalSymlinks`); ignores `--verbose`; non-idiomatic `(error, ...)` returns.
- **Accuracy (6.0/10):** Preflight validation and `gatk` dep check are now fixed (1.1–1.2), but `RunSnpEff` has no atomic temp writes and no reuse/resume check—interrupted runs leave partial files and re-runs recompute everything from scratch.
- **Speed (5.0/10):** Single-threaded `snpEff` + slow Java `gatk VariantsToTable`, writing huge **uncompressed** `.snpEff.vcf` and `.snpEff.tsv` intermediates. Replacing `VariantsToTable` with a streaming Go VCF parser (like `fastfilter.go`) would be 10–50× faster and eliminate the intermediate TSV.

---

## Stage 4: Splitting of `EFF` Field

File: [annotation/annotation.go](annotation/annotation.go#L169-L335)

- **Biological Correctness (5.0/10):**
  - **Field-offset bug:** SnpEff `-o gatk` puts `Exon_Rank` at index 8 inside `(...)`, but `parseEffColumn` ([annotation/annotation.go](annotation/annotation.go#L199-L203)) maps index 8 to `ERRORS`, index 9 (`ERRORS`) to `WARNINGS`, and drops `WARNINGS`.
  - **First-effect only:** Silently drops all effects after the first `Effect(...)` in multi-transcript / multi-allelic `EFF` strings.
- **Code Cleanness (5.0/10):** Mixed-case `"SNPEff_IMPACT"` header typo, `strings.Replace(effFile, ".tsv", "_EFF.tsv", 1)` path bug ([annotation/annotation.go](annotation/annotation.go#L260)) when an ancestor directory contains `.tsv`, and non-idiomatic `(error, string)` return. Scan/write/flush/close errors are now properly checked (1.4).
- **Accuracy (6.0/10):** Output columns `ERRORS`/`WARNINGS` are shifted; lines with unexpected column counts are silently skipped to stderr.
- **Speed (3.5/10):** Calls `regexp.MustCompile` **twice per row** ([annotation/annotation.go](annotation/annotation.go#L186-L193))—20M regex compilations on a 10M-variant file—plus adds another full disk read/write pass of a multi-GB uncompressed TSV. Using `strings.IndexByte` for `(` and `)` would be ~50–100× faster.

---

## Stage 5: Appending PRG Fields

File: [annotation/annotation.go](annotation/annotation.go#L552-L810), [annotation/annotation.go](annotation/annotation.go#L1028-L1200)

- **Biological Correctness (4.5/10):**
  - **Missing hits default `Eval` to `"0"`** ([annotation/annotation.go](annotation/annotation.go#L1163-L1165))—biologically inverted, since `Eval = 0` is the strongest possible BLAST significance.
  - **`QLEN/MATCH_LEN` header is inverted** vs cell value `Length/Qlen` (`MATCH_LEN/QLEN`).
  - **Duplicate `QseqID` keeps last (worst) hit** instead of lowest `Eval` (unlike `genespace.genePrgMap`).
  - **Greedy ID-column selection:** `prgGeneOverlap > 0` beats `prgTransOverlap > 0` even for 1 accidental match vs 15,000 transcript matches; doesn't exclude `""` (intergenic rows); hard-fails on 0 overlap (breaks small/targeted VCFs with no PRG-hit variants).
- **Code Cleanness (5.5/10):** Better after 1.1/1.3/1.4 (`readPrgBlastFile` shared, per-file helpers, bounds & I/O errors checked), but still duplicates the table-enrichment loop between `annotateSuperVcfFile` and `addPrgToFile` and writes non-atomically.
- **Accuracy (6.5/10):** Bounds panic and silent I/O truncation are fixed, and optional `--prg` works cleanly, but the `Eval = "0"` default, inverted ratio label, worst-hit overwrite, and greedy overlap heuristic remain accuracy hazards.
- **Speed (3.0/10):** Buffers the **entire variant table in RAM** (`var allRows [][]string`), risking OOM on large cohorts, and writes yet another multi-GB uncompressed copy to disk.

---

## Stage 6: Appending Functional Descriptions

File: [annotation/annotation.go](annotation/annotation.go#L337-L550), [annotation/annotation.go](annotation/annotation.go#L926-L1200)

- **Biological Correctness (7.0/10):** Correctly optional and defaults missing entries to `"NA"`. Still shares the greedy `descGeneOverlap > 0` vs `descTransOverlap > 0` column-selection bug, hard-fails on 0 overlap, loads header lines as gene keys, and drops columns beyond column 2.
- **Code Cleanness (5.5/10):** Improved after 1.4 (`AddDescriptions` now reuses `readGeneDescriptions`, checks all I/O errors), but column naming differs between standalone `AddDescriptions` (`GENE_DESC`) and `CreateSuperVcf` (`Description`), and `readGeneDescriptions` aborts on any blank/trailing line (`len(fields) < 2`) without trimming whitespace.
- **Accuracy (7.0/10):** Preflight and I/O checks are solid; brittle on trailing newlines or empty description files.
- **Speed (3.0/10):** Shares the same `allRows [][]string` OOM bottleneck in `annotateSuperVcfFile` (and `addDescriptionsToFile`), though combined into one pass with PRG during `CreateSuperVcf`.

---

## Highest-Leverage Upgrade

Replacing `gatk VariantsToTable` + `splitEffColumns` + `annotateSuperVcfFile` with a **single streaming Go pass** directly over the `.snpEff.vcf` (two quick passes or buffered header detection → stream straight to `_SUPER_VCF.tsv`) would simultaneously:

1. Eliminate the `allRows [][]string` OOM risk (**O(1) RAM**),
2. Cut runtime of Stages 3–6 by **10–50×** (no JVM `VariantsToTable`, no per-row regex, no 3× intermediate uncompressed TSV copies), and
3. Fix the remaining Stage 4–6 biological bugs (`Exon_Rank`, `Eval="NA"`, `QLEN/MATCH_LEN`, best-hit PRG, max-overlap column selection) in one clean implementation.

---

## Addendum: Follow-up Review (2026-12-04)

Findings from a second pass over the current code that the sections above do not cover. Functions are referenced by name rather than line number, since line numbers drift with every edit.

### A1. Incomplete merge is annotated silently (High)
- `MergeGvcfs` (`variants/mergeGVCFs.go`) only prints a yellow warning when some chromosome groups fail to merge (`N of M chromosome group(s) merged`), then concatenates the survivors.
- `CreateSuperVcf` has no way to see this: `RunPipeline` returns a non-empty path and `nil`, so the partial VCF is annotated and the run ends with `Super VCF(s) created`. In an end-to-end command the warning is buried under hours of logs.
- **Fix:** make a partial merge an error (or return a sentinel / add a strict option on `RunPipeline` that `CreateSuperVcf` enables).

### A2. Fix 1.1 (fail-fast preflight) is only partial
- `ValidateSuperVcfInputs` calls `checkSnpEffDB`, which only confirms the database name appears in `snpEff databases` output — i.e. it is *declared in `snpEff.config`*.
- A database whose build failed leaves its config entry behind (exactly the case described in the `dbIsBuilt` comment in `annotation/createSnpEffDb.go`), so it passes preflight and `snpEff` fails only after variant calling and filtering are done.
- **Fix:** call `dbIsBuilt(snpEffDir, db)` (same package; `snpEffPaths()` already returns `snpEffDir`) in `ValidateSuperVcfInputs`.

### A3. Zero-overlap hard failure is another late failure
- `annotateSuperVcfFile` errors with `no overlap between variant gene/transcript IDs and PRG QseqID` (or description IDs) only after `snpEff`, `VariantsToTable`, and `splitEffColumns` have completed. Preflight cannot catch it today.
- Besides the max-overlap / empty-key issue in Stage 5, zero overlap is legitimate for small or targeted VCFs and should warn and write `NA`, not fail.
- **Optional fix:** in preflight, compare sidecar IDs against the snpEff database's gene/transcript list (or the GFF used to build it) so a genuine ID-format mismatch fails before variant calling.

### A4. `--merger` still unvalidated for `--caller gatk` (3.2 remains open)
- `createSuperVcfDeps` only checks the merger inside the `deepvariant` branch. `--caller gatk --merger glnexs` passes preflight and fails in `MergeGvcfs` after all gVCFs are created. Caller/merger are also still compared case-sensitively.

### A5. Duplicate work and duplicated snpEff path logic
- `checkSnpEffDB` (a JVM start running `snpEff databases`) runs twice per run: once in `ValidateSuperVcfInputs`, again in `RunSnpEff`.
- `RunSnpEff` derives `snpEff.config` inline instead of calling `snpEffPaths()`, so the symlink fix from 4.3 (`filepath.EvalSymlinks`) would need to be applied in two places.
- PRG and description files are each parsed twice (preflight, then `CreateSuperVcf`). Cheap, but the parsed maps could be returned from preflight and reused.

### A6. Log message encodes the `Eval="0"` bug
- `CreateSuperVcf` prints `No --prg given: skipping PRG hits (PRG columns will be 0)`. Update it together with the Stage 5 `Eval` → `NA` fix.

### A7. Exon_Rank fix needs a real fixture
- The Stage 4 `Exon_Rank` offset analysis matches the GATK-compatible `EFF` layout (9 pipe-separated fields, last = exon), but confirm against one real `snpEff -o gatk` output line before changing `parseEffColumn`, and commit that line as a test fixture so the column mapping is pinned.

### A8. Status of the companion audit (`create_supervcf.md`)
- Items 1.1–1.4 are implemented (1.1 partially — see A2), and `annotation/annotation_test.go` now exists, but `create_supervcf.md` still lists them as open and states there are zero unit tests. Its line numbers have also drifted. Consider merging both audits into one list with a Status column (Fixed / Partial / Open).

### Release note
Stage 5 fixes (`Eval`/PRG `NA`, `QLEN/MATCH_LEN`, best hit, overlap selection) and the Stage 4 `Exon_Rank` fix all change `_SUPER_VCF.tsv` column contents. Ship them together so downstream consumers see a single format change.

