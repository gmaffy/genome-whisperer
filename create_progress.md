 1. Commentary on create_super_vcf_stages_audit.md

  The existing audit’s central diagnosis is accurate: Stages 1–2 (variants/) are well-engineered, concurrent, and resume-aware, whereas Stages 3–6 (annotation/annotation.go) are the main bottleneck in
  speed, RAM, disk amplification, and biological accuracy. Every code-level defect cited in Stages 3–6 and Addendum A1–A8 was verified against HEAD.

  However, several ratings and proposed fixes in create_super_vcf_stages_audit.md need recalibration or critical caveats, and our audit uncovered major additional bugs that the document misses:

  Scorecard & Finding Critique

  1. Stage 1 Accuracy (8.5/10 is too generous for end-to-end CreateSuperVcf; ~6.5/10 is realistic):
      • Addendum A1 is incomplete: A1 notes that MergeGvcfs warns and concatenates partial chromosomes when a merge worker fails (variants/mergeGVCFs.go:823-826). In fact, two earlier silent-drop paths
      happen before that check:
          • CreateGvcfs returns nil error even when per-sample/per-chromosome calling tasks fail (variants/createGvcfs.go:757-779).
          • MergeGvcfs skips any chromosome with len(paths) < expected before building labels (variants/mergeGVCFs.go:728-734). In that scenario len(jointVcfs) == len(labels) evaluates to true, so
          fixing only L823 still annotates a chromosome-incomplete SuperVCF and prints Super VCF(s) created.
      • Critical OOM bug in default BAM/VCF validation (missed by audit): In utils/utils.go:489-508, ValidateBam (when --quick=false, the default) runs samtools view -T ref -h bam—formatting the entire
      30–40× BAM/CRAM as uncompressed SAM to stdout—while runValidation calls cmd.CombinedOutput(), buffering all of stdout into Go heap RAM across numWorkers goroutines in FindSampleAlignments
      (variants/createGvcfs.go:190, L297). Uncompressed ValidateGvcf (utils/utils.go:486) has the exact same CombinedOutput() OOM hazard.
      • Missing samtools dependency check (missed by audit): FindSampleAlignments shells out to samtools via ValidateBam, yet cmd/CreateSuperVcf.go:141-157 never checks "samtools" in createSuperVcfDeps.
      Without samtools on PATH, every sample silently fails validation and is reported as having an invalid alignment.
      • No reuse check on .all.vcf.gz concatenation (missed by audit): Even when all per-chromosome .joint.vcf.gz files are reused, MergeGvcfs (variants/mergeGVCFs.go:830-843) unconditionally re-runs
      single-threaded Java gatk MergeVcfs to overwrite .all.vcf.gz.
  2. Stage 2 Accuracy & Speed (9.0 / 9.5 — two subtle reuse/CSI bugs missed):
      • Silent stale reuse when .all.vcf.gz changes without sample-set changes: staleFilteredVcf (variants/fastfilter.go:196-230) checks only the threshold stamp and sample names—never input file size,
      mtime, or contig/record counts. If a previously missing chromosome or repaired gVCF is merged into .all.vcf.gz for the same cohort, FilterVcf reuses the stale .hard_filtered.vcf.gz.
      • ** Giant-chromosome .csi reuse loop bug:** fastfilter.go falls back to .csi for >536.8 Mb chromosomes (variants/fastfilter.go:1163-1169), but on the next run staleFilteredVcf calls
      ValidateGvcf(..., quick=false) (utils/utils.go:484), which hardcodes bcftools index --tbi --force, failing on >536.8 Mb coordinates and forcing a full re-filter every time.
      • Thread oversubscription: openVCF (up to 8 BGZF threads) + GOMAXPROCS filter workers + 2 × GOMAXPROCS bgzfWriter pools (hfW + badW in variants/fastfilter.go:1003-1035) spawn 3×GOMAXPROCS + 8
      CPU-bound goroutines concurrently.
  3. Stages 3–4 Nuance (-o gatk vs ANN and 1-row-per-variant contract):
      • The audit criticizes Stage 3 for -o gatk and Stage 4 for keeping only the first effect. Note that SnpEff’s -o gatk mode itself restricts output to a single highest-impact effect per variant and
      uses the 9-field GATK EFF layout (Impact|Functional_Class|Codon_Change|AA_Change|Gene_Name|Biotype|Coding|Transcript_ID|Exon_Rank[|ERRORS[|WARNINGS]]), which confirms the index-8 Exon_Rank bug in
      parseEffColumn (annotation/annotation.go:202-212).
      • Important constraint missed by audit: Downstream tools—GeneSpace (genespace/genespace.go:328-355) and MarkerDesignPipeline (markerdesign/markerdesign.go:141-164)—assume 1 row per variant site.
      Exploding multi-transcript ANN entries into multiple rows would double-count NumSigSNPs in GeneSpace and duplicate KASP markers in MarkerDesignPipeline. Migrating to ANN must still select one
      primary/highest-impact annotation per row (optionally summarizing secondary hits in a single column).
  4. Four Hidden Traps in the Audit’s "Highest-Leverage Upgrade" (Streaming Go Replacement for VariantsToTable):
  Replacing gatk VariantsToTable + splitEffColumns + annotateSuperVcfFile with a streaming Go pass is indeed the single highest-impact upgrade, provided it preserves four unstated contracts:
      1. Decoded base genotypes (-GF GT): VariantsToTable emits allele bases (A/G, A/*, ./.), not VCF numeric indices (0/1). markerdesign.simplify (markerdesign/markerdesign.go:222-243) keys on
      nucleotide letters—emitting 0/1 will turn every genotype into N.
      2. Synthesized TYPE column (-F TYPE): TYPE (SNP, INDEL, MNP, MIXED, SYMBOLIC) is computed by GATK from REF/ALT, not read from INFO.
      3. Per-sample column interleaving: With --bsaseq, VariantsToTable orders columns per sample (S1.GT, S1.AD, S1.DP, S1.GQ, S2.GT, …) and renders missing site fields as NA.
      4. Warehouse suffix contract: ScanWarehouse (warehouse/standard.go:119, warehouse/joint.go:67) detects SuperVCFs via SuffixSuperTsv = ".snpEff_EFF_SUPER_VCF.tsv". Naming a direct-streamed file
      <stem>_SUPER_VCF.tsv will break warehouse detection unless warehouse is updated alongside it.
  5. Unresolved CLI Gaps Dropped When create_supervcf.md Was Deleted (Addendum A8):
      • git status shows create_supervcf.md deleted, meaning several still-open bugs documented only there are missing from create_super_vcf_stages_audit.md: --no-merging is accepted and fails after
      Stage 1 (cmd/CreateSuperVcf.go:121); --config resolves --genomes-dir before reading Species: and ignores cfg.Version (cmd/CreateSuperVcf.go:42-90); DefaultHardFilterConfig() is duplicated inline
      (cmd/CreateSuperVcf.go:93-99); and inputDetection (annotation/annotation.go:891-940) is dead code.

  ──────
  2. Stage-by-Stage Optimization & Fix TODOs

  Stage 0: CLI Orchestration & Fail-Fast Preflight (cmd/CreateSuperVcf.go)

  [ ] Reject incompatible flags immediately: Error up front if --no-merging is set; normalise --caller and --merger with strings.ToLower and validate merger (gatk or glnexus) under --caller gatk too.
  [ ] Fix --config + --genomes-dir ordering & Version:: Load utils.ReadConfig before utils.ResolveRefFasta, and populate opts.RefVer = cfg.Version when --ref-version is unset.
  [ ] Expose missing pipeline flags & deduplicate defaults: Add --bqsr (default true), --light-filtering, and --min-gq; replace the inline threshold struct with variants.DefaultHardFilterConfig().
  [ ] Complete dependency & snpEff preflight: Add "samtools" to createSuperVcfDeps (when verification is enabled); remove "gatk" requirement for DeepVariant once VariantsToTable is ported to Go; call
  dbIsBuilt(snpEffDir, db) (annotation/createSnpEffDb.go:35-38) inside ValidateSuperVcfInputs and return the parsed geneDesc/prgMap maps + snpEffConfig so Stage 3–6 does not re-run JVM snpEff databases
  or re-parse sidecars.

  Stage 1: Variant Calling (CreateGvcfs + MergeGvcfs) (variants/createGvcfs.go, variants/mergeGVCFs.go, utils/utils.go)

  [ ] Fix OOM in ValidateBam & ValidateGvcf (utils/utils.go:459-508): Stream samtools view / bcftools view stdout to io.Discard (capture only bounded Stderr), pass -@ <threads> to samtools view, and
  avoid mutating .tbi files during read-only validation (use CSI when .csi exists).
  [ ] Enforce strict completeness under CreateSuperVcf: Add StrictCompleteness bool on variants.Options so any failed task in CreateGvcfs, skipped incomplete chromosome in MergeGvcfs, or failed merge
  worker aborts instead of annotating a partial genome.
  [ ] Pass thread & JVM heap budgets to HaplotypeCaller (variants/createGvcfs.go:957-962): Add --native-pair-hmm-threads <opts.Threads> and bounded --java-options "-Xmx<memPerWorker>g -
  XX:ParallelGCThreads=2" so maxParallel GATK workers utilize allocated cores without GC thrashing or heap oversubscription.
  [ ] Harden docker run in DeepVariant (variants/createGvcfs.go:1001-1010): Add --rm and --user $(id -u):$(id -g) so root-owned artifacts and exited containers do not accumulate, and write .g.vcf.gz
  via .tmp + rename.
  [ ] Speed up concatenation & add .all.vcf.gz reuse (variants/mergeGVCFs.go:830-843, L1155-L1207):
      • Skip ConcatenateVcfs when .all.vcf.gz already matches a recorded fingerprint of the per-chromosome .joint.vcf.gz inputs.
      • Replace single-threaded Java gatk MergeVcfs with bcftools concat --naive -Oz --write-index=tbi -o <tmp> <vcfs...> (orders of magnitude faster; zero decompression/recompression when headers
      match; fall back to non-naive bcftools concat --threads if sample/header lines differ).
  [ ] Eliminate GLnexus NAS intermediate & ARG_MAX risk (variants/mergeGVCFs.go:603-619): Pass gVCFs via --list <file> instead of command-line args, and pipe glnexus_cli ... | bcftools view -Oz --
  write-index -@ <threads> -o <tmp.vcf.gz> - directly without writing an intermediate multi-GB .bcf to JointVcfDir.
  [ ] Parallelize/lightweight gVCF header scans: Read #CHROM headers in vcfSampleNames (variants/mergeGVCFs.go:84-112) using a single-stream gzip reader instead of spawning an 8-goroutine bgzf.
  NewReader per file, and parallelize FindExistingGvcfs (variants/mergeGVCFs.go:308-325).

  Stage 2: Hard Filtering (variants/fastfilter.go, variants/bgzfwriter.go)

  [ ] Stamp input provenance for staleness detection (variants/fastfilter.go:171-230): Record input VCF size/mtime/record-count in ##GenomeWhispererHardFilter= so rebuilt .all.vcf.gz cohorts with
  unchanged sample names trigger re-filtering.
  [ ] Write atomically via .tmp + os.Rename (variants/fastfilter.go:985-1175): Write .hard_filtered.vcf.gz, .lowqual.vcf.gz, and .tbi/.csi to temporary paths and atomically rename on clean close.
  [ ] Right-size worker pools & .lowqual compression: Cap BGZF writer goroutines across hfW + badW so total reader + filter + compressor workers stay proportional to GOMAXPROCS, and use flate.BestSpeed
  (level = 1) on badW (.lowqual.vcf.gz) to cut CPU time.
  [ ] Tighten DeepVariant GQ & .lowqual semantics (variants/fastfilter.go:721-752): Require GQ >= minGQ on at least one ALT-carrying genotype (rather than passing sites solely on a 0/0 reference
  sample), and optionally stamp the dropReason tag into FILTER in .lowqual.vcf.gz.

  Stage 3: SnpEff Annotation & Table Extraction (annotation/annotation.go:31-170)

  [x] Replace gatk VariantsToTable with a parallel Go VCF streamer: Reuse the BGZF reader/arena pattern from variants/fastfilter.go:265-311 to stream annotated VCF records directly into the SuperVCF
  writer—decoding GT indices to nucleotide bases (A/G), synthesizing TYPE, formatting per-sample GT[/AD/DP/GQ], and eliminating the multi-GB .snpEff.tsv intermediate and JVM startup.
      ✔ Done (2026-12-04): utils/variantstotable.go; EFF is split in-stream via VariantsToTableOptions.EFFExpand, so snpEff stdout → .snpEff.vcf.gz + .snpEff_EFF.tsv in one
      pass with no .snpEff.tsv. Contracts pinned in utils/variantstotable_test.go. Record parsing stays single-threaded on purpose: the input is snpEff's stdout, which is
      far slower than the parser; BGZF compression is parallel.
  [x] Stream or compress SnpEff output & route stats out of CWD:
      • Pass -Xmx<heap>g, -noLog, and -stats <outDir>/<stem>.snpEff_summary.html (or -noStats when summary HTML isn't needed) so CWD is never polluted.
      • Pipe snpEff stdout directly into the Go SuperVCF streamer (teeing to a parallel bgzfWriter <stem>.snpEff.vcf.gz if keeping the annotated VCF is required), eliminating the huge uncompressed .
      snpEff.vcf on disk; for huge cohorts, optionally scatter snpEff per chromosome in parallel (-noStats) and concatenate.
      ✔ Done: -stats/-noLog/_JAVA_OPTIONS=-Xmx4g default, stdout piped and teed to bgzf. Deferred (optional): per-chromosome snpEff scatter.
  [x] Eliminate shell interpolation & symlink fragility: Execute snpEff via exec.Command (no bash -c), unify config lookup in snpEffPaths() using filepath.EvalSymlinks, and replace the snpEff databases
  | grep | awk pipeline with direct snpEff.config + dbIsBuilt (snpEffectPredictor.bin) inspection.
  [x] Add resume/reuse & atomic output: Skip SnpEff + table generation if the final SuperVCF exists and matches an input/DB/sidecar fingerprint; write via .tmp + os.Rename.
      ✔ Done: <stem>.snpEff.done (VCF + snpEff.config + predictor + schema) and <SUPER_VCF>.tsv.done (EFF table + desc + PRG + schema), both written atomically and
      removed before a rerun. Bump annotationTableSchema when the table layout changes (e.g. Stage 4 Exon_Rank fix).

  Stage 4: Parsing Effect Annotations (annotation/annotation.go:172-337)

  [x] Fuse into the Stage 3 streaming pass: Parse EFF (or primary ANN) in memory per VCF record so _EFF.tsv is never written to disk (cutting a full multi-GB read/write pass) and delete dead
  inputDetection (annotation/annotation.go:891).
      ✔ Done (2026-12-04): EFF is parsed in-stream (appendSplitEFF via EFFExpand); inputDetection stub deleted. .snpEff_EFF.tsv is still written on purpose: it is the
      RunSnpEff deliverable and the input to Stages 5–6. Dropping it from CreateSuperVcf belongs to the Stage 6 single streaming writer.
  [x] Replace per-row regexp.MustCompile with zero-alloc byte/string slicing (annotation/annotation.go:186-215): Locate '(' and ')' with strings.IndexByte and split innerContent on '|' (~50–100× faster,
  zero regex compilations).
  [x] Fix the Exon_Rank index-8 offset bug: Map index 8 to SNPEFF_EXON_RANK (or skip index 8 explicitly if keeping the current 11-column header) so Exon_Rank stops polluting ERRORS and shifting ERRORS
  into WARNINGS; pin with a real snpEff test fixture.
      ✔ Done: layout checked against snpEff source (-o gatk → FORMAT_EFF_2, one effect: 9 fixed fields ending in Exon_Rank, then an optional single field of
      errors+warnings joined by '+'). New SNPEFF_EXON_RANK column (12 split columns); ERROR* codes → ERRORS, others → WARNINGS. annotationTableSchema bumped to v3.
      Fixtures in annotation/stage3_test.go follow VcfEffect.createEffField (no local snpEff to capture real output).
  [x] Fix suffix & missing-value edge cases: Replace strings.Replace(effFile, ".tsv", "_EFF.tsv", 1) with strings.TrimSuffix in standalone splitEffColumns, handle missing EFF (./NA) cleanly, and
  coordinate final filename suffix with warehouse.SuffixSuperTsv (warehouse/standard.go:119).
      ✔ Done: TrimSuffix already in place (now tested); missing EFF (empty/./NA) → NA in all 12 columns; test pins superVcfOutputName to warehouse.SuffixSuperTsv.

  Stage 5: Appending PRG BLAST Fields (annotation/annotation.go:572-889, L1053-L1239)

  [ ] Eliminate allRows [][]string OOM by streaming in O(1) RAM:
      • Determine SNPEFF_GENE_NAME vs SNPEFF_TRANSCRIPT_ID before streaming (either against the snpEff DB / GFF in preflight, or by buffering at most the first K e.g. 10,000 non-intergenic records in
      memory before flushing and streaming the rest in a single pass).
  [ ] Fix biological defects in PRG values & deduplication:
      • Change missing-hit defaults from "0" to "NA" (especially Eval, where "0" falsely indicates maximum BLAST significance) and update the log message at annotation/annotation.go:1017.
      • Reconcile the inverted ratio header (MATCH_LEN/QLEN vs cell value Length/Qlen).
      • Keep the best hit per QseqID in readPrgBlastFile (lowest numeric Eval, tie-breaking on highest Bitscore, matching genespace/genespace.go:255) instead of overwriting with the last row.
  [ ] Fix ID-column overlap heuristic: Ignore empty "" IDs, pick max(prgGeneOverlap, prgTransOverlap) rather than greedy prgGeneOverlap > 0, and downgrade 0 overlap on valid small/targeted VCFs from a
  hard late crash to a warning that emits NA (while catching true ID-format mismatches in preflight).

  Stage 6: Appending Functional Descriptions (annotation/annotation.go:339-570, L942-L965)

  [ ] Fuse into the single O(1)-RAM streaming writer & unify enrichment code: Share one streaming join helper across CreateSuperVcf, AddDescriptions, and AddPrg, using a 1 MiB bufio.WriterSize (bufio.
  NewWriterSize(out, 1<<20)) and avoiding strings.Join(append(fields, ...), "\t") per-row slice reallocations.
  [ ] Harden readGeneDescriptions (annotation/annotation.go:943-965): Skip blank/comment lines, trim \r\n and whitespace, split with strings.SplitN(line, "\t", 2) (preserving tabs/extra text in
  descriptions), skip optional header lines (gene_id\tdescription), and reject empty maps cleanly.
  [ ] Apply the same max-overlap / non-empty key / zero-overlap warning logic as Stage 5, and standardize the description column header (Description vs GENE_DESC) across CreateSuperVcf and
  AddDescriptions.

