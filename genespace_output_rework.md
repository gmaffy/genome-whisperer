# GeneSpace output rework

Status: implemented (2026-12-10). Code: `genespace/genespace.go`, `genespace/formatted.go`,
`cmd/GeneSpace.go`; tests in `genespace/formatted_test.go` and `genespace/genespace_test.go`.

## Decisions

| Question | Decision |
|---|---|
| Tier | Keep the current A–D tier (variant score from concordance + function score) |
| Concordant variants | No separate sheet: flagged in the Variants sheet with a `CANDIDATE_MARKER` column (no row highlight, the genotype colouring already fills the rows) |
| Variants sheet window | Exactly the QTL coordinates (`--start`–`--stop`), no flank or promoter margin |
| Marker names | Left out (no MARKER_NAME / SOURCE, no `--marker-db`) |
| Code | GeneSpace keeps its own copy of the genotype coding, split tests and colouring; it does not import `markerdesign` |
| Legend | Kept, updated |

## Output: `GeneSpace_<chrom>_<start>-<stop>.xlsx`

### Sheet 1: GeneSpace

One row per gene, sorted best first and filled with the tier colour.

| Gene | Chrom | Start | Stop | PRG %Identity | PRG Match/Qlen | PRG E-value | Gene description | # Variants | # Sig SNPs | # ResNotSus (DOM) | # SusNotRes (REC) | Tier |

- **Counting window:** the gene body plus the promoter window (`--promoter-length`), the same window the tier uses.
- **# Sig SNPs:** variants whose effect isn't upstream, downstream, synonymous, intronic or intergenic.
- **# ResNotSus (DOM):** MarkerDesignPipeline's RES_NOT_SUS test on one-letter codes. Missing susceptible calls are ignored. The called susceptible lines must all share one homozygous code. Every resistant line must be called and must never have that code; a resistant het passes. This means resistance is dominant.
- **# SusNotRes (REC):** the SUS_NOT_RES test, the same test with the groups swapped. This means resistance is recessive.
- **Tier:** unchanged. The DOM and REC counts don't feed into it.
- **Removed from the sheet:** Strand, Variants/kb, # Concordant, Best concordance and mode, the top variant's fields, Variant score, PRG coverage, Matched terms, TF, Function score. These are still computed and still used for scoring and sorting.
- **`GeneSpace_<chrom>_<start>-<stop>.tsv`:** the same columns as this sheet.

### Sheet 2: Variants

Every variant within the exact QTL coordinates, in MarkerDesignPipeline's FORMATED.COLOURED layout.

- **Column order:** CHROM, POS, **CANDIDATE_MARKER**, REF, ALT, QUAL, TYPE, then the resistant lines' genotypes, the susceptible lines', all other samples', then the remaining table columns in their order (snpEff, PercIdent, MATCH_LEN/QLEN, Eval, Description), then REF_CODE and INDEL_MULTILEN.
- **Genotype codes:**
  - A/C/G/T: homozygous SNP
  - `+` / `-`: the longer / shorter allele at an indel (`*` codes as `-`)
  - M R W S Y K: SNP het
  - `0`: indel het
  - `N`: missing

  Genotypes may be bases (`A/G`) or allele indices (`0/1`).
- **Colouring:** conditional formatting as in MarkerDesign: het orange, equal to REF_CODE light blue, any other call yellow, N not coloured.
- **CANDIDATE_MARKER:** `YES` when the variant's concordance is at least `--min-concordance`, using the same test as the tier (the GoBSAseq `Tester` when one is given). Otherwise blank.
- **PRG and description columns:** taken from the table when it has them. Otherwise they're added and filled from GeneSpace's own PRG and description files, looked up by SNPEFF_GENE_NAME, then SNPEFF_TRANSCRIPT_ID.
- **Layout:** the header and the CHROM, POS and CANDIDATE_MARKER columns are frozen; the header has a filter. Resistant and susceptible headers are green and brown.
- **Row limit:** an Excel sheet holds at most 1,048,575 data rows; beyond that, the first rows are written with a warning.

### Sheet 3: Legend

- tier rules
- variant and function score tables
- definitions of the GeneSpace columns (# Variants, # Sig SNPs, DOM, REC)
- the Variants sheet's rows, CANDIDATE_MARKER, genotype codes, REF_CODE and INDEL_MULTILEN
- genotype colours
- the trait profile

## Code changes

- **`genespace/formatted.go` (new):**
  - `newSiteCodes` / `code`: one-letter genotype codes
  - `codeSplits`: the RES_NOT_SUS / SUS_NOT_RES tests
  - `variantColumns` and `writeVariantsSheet`: the Variants sheet
- **`genespace/genespace.go`:**
  - `Variant` gains `ResNotSus`, `SusNotRes` and the full table `Row`.
  - `readVariants` also returns the header.
  - `GeneSpaceRow` gains `NumSig`, `NumResNotSus` and `NumSusNotRes`, and loses `ConcordantVariants` (the `ConcordantVariant` type is removed).
  - `isSigEffect` is added.
  - A `Tester` result is cached per variant, so each variant is tested once.
  - The new sheet 1 columns, the Variants sheet and the Legend replace the Concordant Variants sheet.
  - `WriteGeneSpaceExcel` now takes a `variantSheetInput`.
- **`cmd/GeneSpace.go`:** help text describes the new sheets.
- **Tests:**
  - New: genotype codes, split tests, sig effects, workbook layout (sheet list, headers, counts, column order, CANDIDATE_MARKER, exact window, colouring, frozen panes, legend), and keeping the table's own annotation columns.
  - Updated: the end-to-end and TSV tests.
  - Removed: the `classifyGT` test.

## Verification

- `go test ./...` passes.
- **Real run:** maxima v1.1 super VCF, Cma_Chr01:1,000,000–1,500,000, with placeholder lines (R = MAX-R-1B, PH; S = MAX-S-2B, MB). It took 9 s.
  - 95 genes, 8,503 variants on the Variants sheet, 39 of them `YES`.
  - The sheets, colouring and frozen panes were as specified.
