package annotation

import (
	"bytes"
	"strings"
)

// SnpEffEffect holds one parsed primary variant annotation (from VCF INFO/ANN
// or legacy GATK-mode INFO/EFF).
type SnpEffEffect struct {
	Allele            string
	Effect            string
	Impact            string
	FunctionalClass   string
	CodonChange       string
	AminoAcidChange   string
	GeneName          string
	TranscriptBiotype string
	GeneCoding        string
	TranscriptID      string
	ExonRank          string
	Errors            string
	Warnings          string
}

// snpEffAnnHeaders names the 13 columns written by Stage 3 streaming annotation
// (INFO/ANN primary selection with legacy INFO/EFF fallback).
var snpEffAnnHeaders = []string{
	"SNPEFF_ALLELE",
	"SNPEFF_EFFECT", "SNPEff_IMPACT", "SNPEFF_FUNCTIONAL_CLASS",
	"SNPEFF_CODON_CHANGE", "SNPEFF_AMINO_ACID_CHANGE", "SNPEFF_GENE_NAME",
	"SNPEFF_TRANSCRIPT_BIOTYPE", "SNPEFF_GENE_CODING",
	"SNPEFF_TRANSCRIPT_ID", "SNPEFF_EXON_RANK", "ERRORS", "WARNINGS",
}

// snpEffSplitHeaders names the 12 legacy columns that replace a raw EFF column
// in standalone splitEffColumns (retained for backwards compatibility with raw
// GATK-mode EFF tables).
var snpEffSplitHeaders = snpEffAnnHeaders[1:]

// effFixedFields is the number of '|' fields snpEff writes inside parentheses
// in GATK mode (Impact .. Exon_Rank).
const effFixedFields = 9

// annTotalFields is the number of '|' fields in standard VCF 4.2+ INFO/ANN.
const annTotalFields = 16

type effParts struct {
	missing bool
	// fixed[0] is the effect name; fixed[1..9] are Impact, Functional_Class,
	// Codon_Change, Amino_Acid_Change, Gene_Name, Transcript_BioType,
	// Gene_Coding, Transcript_ID and Exon_Rank.
	fixed   [1 + effFixedFields][]byte
	errWarn []byte
}

type annEntry struct {
	allele       []byte
	effect       []byte
	impact       []byte
	funcClass    []byte
	codonChange  []byte
	aaChange     []byte
	geneName     []byte
	biotype      []byte
	geneCoding   []byte
	transcriptID []byte
	exonRank     []byte
	errWarn      []byte
}

// isMissingEFF reports whether a raw INFO annotation value means "absent".
func isMissingEFF(v []byte) bool {
	v = bytes.TrimSpace(v)
	return len(v) == 0 || bytes.Equal(v, []byte(".")) || bytes.Equal(v, []byte("NA"))
}

func isSpanningOrNonRefAllele(a []byte) bool {
	return len(a) == 0 || (len(a) == 1 && (a[0] == '*' || a[0] == '.')) || bytes.Equal(a, []byte("<NON_REF>"))
}

func firstVariantAlt(alts [][]byte) []byte {
	for _, a := range alts {
		if !isSpanningOrNonRefAllele(a) {
			return a
		}
	}
	for _, a := range alts {
		if len(a) > 0 && !(len(a) == 1 && a[0] == '.') {
			return a
		}
	}
	return []byte("NA")
}

func impactRank(impact []byte) int {
	switch string(impact) {
	case "HIGH":
		return 4
	case "MODERATE":
		return 3
	case "LOW":
		return 2
	case "MODIFIER":
		return 1
	default:
		return 0
	}
}

func deriveFunctionalClass(effect []byte) []byte {
	switch {
	case bytes.Contains(effect, []byte("stop_gained")):
		return []byte("NONSENSE")
	case bytes.Contains(effect, []byte("missense_variant")):
		return []byte("MISSENSE")
	case bytes.Contains(effect, []byte("synonymous_variant")),
		bytes.Contains(effect, []byte("start_retained_variant")),
		bytes.Contains(effect, []byte("stop_retained_variant")):
		return []byte("SILENT")
	default:
		return nil
	}
}

func deriveGeneCoding(biotype, hgvsp, cdsPos, featureID []byte) []byte {
	if bytes.Equal(biotype, []byte("protein_coding")) || len(hgvsp) > 0 || len(cdsPos) > 0 {
		return []byte("CODING")
	}
	if len(featureID) > 0 || len(biotype) > 0 {
		return []byte("NON_CODING")
	}
	return nil
}

// parseSingleANN splits one comma-free standard VCF ANN entry into its fields.
// Standard VCF Annotation 1.0 layout (16 pipe-delimited fields):
//
//	0:Allele | 1:Annotation | 2:Annotation_Impact | 3:Gene_Name | 4:Gene_ID |
//	5:Feature_Type | 6:Feature_ID | 7:Transcript_BioType | 8:Rank | 9:HGVS.c |
//	10:HGVS.p | 11:cDNA.pos/len | 12:CDS.pos/len | 13:AA.pos/len | 14:Distance |
//	15:ERRORS/WARNINGS/INFO
func parseSingleANN(raw []byte) annEntry {
	var f [annTotalFields][]byte
	rest := raw
	for i := range annTotalFields {
		if i == annTotalFields-1 {
			f[i] = bytes.TrimSpace(rest)
			break
		}
		bar := bytes.IndexByte(rest, '|')
		if bar < 0 {
			f[i] = bytes.TrimSpace(rest)
			break
		}
		f[i] = bytes.TrimSpace(rest[:bar])
		rest = rest[bar+1:]
	}

	geneName := f[3]
	if len(geneName) == 0 {
		geneName = f[4] // fall back to Gene_ID when GFF3 omits Name=
	}
	codonChange := f[9]
	if len(codonChange) == 0 {
		codonChange = f[14] // keep distance for upstream/downstream variants
	}

	return annEntry{
		allele:       f[0],
		effect:       f[1],
		impact:       f[2],
		funcClass:    deriveFunctionalClass(f[1]),
		codonChange:  codonChange,
		aaChange:     f[10],
		geneName:     geneName,
		biotype:      f[7],
		geneCoding:   deriveGeneCoding(f[7], f[10], f[12], f[6]),
		transcriptID: f[6],
		exonRank:     f[8],
		errWarn:      f[15],
	}
}

// selectPrimaryANN picks the single highest-impact annotation from a standard
// comma-separated VCF INFO/ANN string while skipping spanning-deletion ("*")
// and "<NON_REF>" entries whenever any real variant allele entry exists. Ties
// keep the first entry (preserving SnpEff's canonical/transcript priority order).
func selectPrimaryANN(ann []byte) (best annEntry, ok bool) {
	if isMissingEFF(ann) {
		return annEntry{}, false
	}

	var (
		hasReal  bool
		bestRank = -1

		hasFallback  bool
		fallback     annEntry
		fallbackRank = -1
	)

	rest := ann
	for len(rest) > 0 {
		tok := rest
		if comma := bytes.IndexByte(rest, ','); comma >= 0 {
			tok, rest = rest[:comma], rest[comma+1:]
		} else {
			rest = nil
		}
		tok = bytes.TrimSpace(tok)
		if len(tok) == 0 {
			continue
		}
		entry := parseSingleANN(tok)
		rank := impactRank(entry.impact)

		if isSpanningOrNonRefAllele(entry.allele) {
			if !hasFallback || rank > fallbackRank {
				fallback = entry
				fallbackRank = rank
				hasFallback = true
			}
			continue
		}
		if !hasReal || rank > bestRank {
			best = entry
			bestRank = rank
			hasReal = true
		}
	}

	if hasReal {
		return best, true
	}
	if hasFallback {
		return fallback, true
	}
	return annEntry{}, false
}

// parseEFF splits one EFF value as written by `snpEff -o gatk`, which uses
// EFF format version 2 and keeps a single (highest-impact) effect:
//
//	Effect(Impact|Functional_Class|Codon_Change|Amino_Acid_Change|Gene_Name|
//	       Transcript_BioType|Gene_Coding|Transcript_ID|Exon_Rank[|Errors+Warnings])
//
// snpEff appends the last field only when non-empty, joining errors and then
// warnings with '+'. If several comma-separated effects are present, only the
// first is read. Fields are trimmed; absent fields are empty. No allocation.
func parseEFF(eff []byte) (p effParts) {
	if isMissingEFF(eff) {
		p.missing = true
		return p
	}
	if comma := bytes.IndexByte(eff, ','); comma >= 0 {
		eff = eff[:comma]
	}
	open := bytes.IndexByte(eff, '(')
	if open < 0 {
		p.fixed[0] = bytes.TrimSpace(eff)
		return p
	}
	p.fixed[0] = bytes.TrimSpace(eff[:open])
	inner := eff[open+1:]
	if end := bytes.LastIndexByte(inner, ')'); end >= 0 {
		inner = inner[:end]
	}
	for i := 1; i <= effFixedFields; i++ {
		bar := bytes.IndexByte(inner, '|')
		if bar < 0 {
			p.fixed[i] = bytes.TrimSpace(inner)
			return p
		}
		p.fixed[i] = bytes.TrimSpace(inner[:bar])
		inner = inner[bar+1:]
	}
	p.errWarn = bytes.TrimSpace(inner)
	return p
}

// appendErrWarn appends the '+'/'&'/'/'-separated codes in ew whose kind
// matches wantErrors (codes starting with "ERROR") to dst, joined by '+'.
func appendErrWarn(dst, ew []byte, wantErrors bool) []byte {
	first := true
	for len(ew) > 0 {
		sep := -1
		for i, b := range ew {
			if b == '+' || b == '&' || b == '/' {
				sep = i
				break
			}
		}
		tok := ew
		if sep >= 0 {
			tok, ew = ew[:sep], ew[sep+1:]
		} else {
			ew = nil
		}
		tok = bytes.TrimSpace(tok)
		if len(tok) == 0 || bytes.HasPrefix(tok, []byte("ERROR")) != wantErrors {
			continue
		}
		if !first {
			dst = append(dst, '+')
		}
		dst = append(dst, tok...)
		first = false
	}
	return dst
}

// appendSplitEFF appends the 12 legacy EFF columns to dst. A missing EFF
// becomes "NA" in every column.
func appendSplitEFF(dst, eff []byte) []byte {
	p := parseEFF(eff)
	if p.missing {
		for i := range snpEffSplitHeaders {
			if i > 0 {
				dst = append(dst, '\t')
			}
			dst = append(dst, "NA"...)
		}
		return dst
	}
	for i, v := range p.fixed {
		if i > 0 {
			dst = append(dst, '\t')
		}
		dst = append(dst, v...)
	}
	dst = append(dst, '\t')
	dst = appendErrWarn(dst, p.errWarn, true)
	dst = append(dst, '\t')
	dst = appendErrWarn(dst, p.errWarn, false)
	return dst
}

// appendSplitAnnotation appends the 13 snpEffAnnHeaders columns to dst,
// preferring standard VCF INFO/ANN (allele-aware, ignoring "*") and falling
// back to legacy GATK-mode INFO/EFF when ANN is absent.
func appendSplitAnnotation(dst, ann, eff []byte, alts [][]byte) []byte {
	if entry, ok := selectPrimaryANN(ann); ok {
		dst = append(dst, entry.allele...)
		dst = append(dst, '\t')
		dst = append(dst, entry.effect...)
		dst = append(dst, '\t')
		dst = append(dst, entry.impact...)
		dst = append(dst, '\t')
		dst = append(dst, entry.funcClass...)
		dst = append(dst, '\t')
		dst = append(dst, entry.codonChange...)
		dst = append(dst, '\t')
		dst = append(dst, entry.aaChange...)
		dst = append(dst, '\t')
		dst = append(dst, entry.geneName...)
		dst = append(dst, '\t')
		dst = append(dst, entry.biotype...)
		dst = append(dst, '\t')
		dst = append(dst, entry.geneCoding...)
		dst = append(dst, '\t')
		dst = append(dst, entry.transcriptID...)
		dst = append(dst, '\t')
		dst = append(dst, entry.exonRank...)
		dst = append(dst, '\t')
		dst = appendErrWarn(dst, entry.errWarn, true)
		dst = append(dst, '\t')
		dst = appendErrWarn(dst, entry.errWarn, false)
		return dst
	}
	if !isMissingEFF(eff) {
		dst = append(dst, firstVariantAlt(alts)...)
		dst = append(dst, '\t')
		return appendSplitEFF(dst, eff)
	}
	for i := range snpEffAnnHeaders {
		if i > 0 {
			dst = append(dst, '\t')
		}
		dst = append(dst, "NA"...)
	}
	return dst
}

func parseEffColumn(effColValue string) SnpEffEffect {
	cols := strings.Split(string(appendSplitEFF(nil, []byte(effColValue))), "\t")
	return SnpEffEffect{
		Effect:            cols[0],
		Impact:            cols[1],
		FunctionalClass:   cols[2],
		CodonChange:       cols[3],
		AminoAcidChange:   cols[4],
		GeneName:          cols[5],
		TranscriptBiotype: cols[6],
		GeneCoding:        cols[7],
		TranscriptID:      cols[8],
		ExonRank:          cols[9],
		Errors:            cols[10],
		Warnings:          cols[11],
	}
}

func parseAnnColumn(annColValue string) SnpEffEffect {
	cols := strings.Split(string(appendSplitAnnotation(nil, []byte(annColValue), nil, nil)), "\t")
	return SnpEffEffect{
		Allele:            cols[0],
		Effect:            cols[1],
		Impact:            cols[2],
		FunctionalClass:   cols[3],
		CodonChange:       cols[4],
		AminoAcidChange:   cols[5],
		GeneName:          cols[6],
		TranscriptBiotype: cols[7],
		GeneCoding:        cols[8],
		TranscriptID:      cols[9],
		ExonRank:          cols[10],
		Errors:            cols[11],
		Warnings:          cols[12],
	}
}
