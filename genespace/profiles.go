package genespace

import (
	"fmt"
	"regexp"
	"sort"
	"strings"
)

// Term is one gene-description pattern in a trait profile. Label is what the
// "Matched terms" column shows, so a user can see why a gene scored. When
// Exclude is set and matches the description, the term is suppressed to avoid
// known non-target homonyms (e.g. DELLA RGA, developmental LRR-RLKs, ribosomal RPS).
type Term struct {
	Label   string
	Re      *regexp.Regexp
	Exclude *regexp.Regexp
}

// Profile holds the trait-specific knowledge GeneSpace uses to judge how
// plausible a gene is for the trait. Everything else in the scoring (genotype
// concordance, variant impact) is trait-independent.
//
//	Strong – gene families with a direct, well-established role in the trait.
//	Weak   – families that are often involved but are large or indirect.
//	TF     – transcription-factor families that commonly regulate the trait.
type Profile struct {
	Name        string
	Description string
	Strong      []Term
	Weak        []Term
	TF          []Term
}

// term compiles a case-insensitive pattern. Patterns use \b word boundaries so
// short family names don't match inside unrelated words ("ERF" in
// "superfamily", "RGA" in "organ", "NAC" in "spinach").
func term(label, pattern string) Term {
	return Term{Label: label, Re: regexp.MustCompile(`(?i)` + pattern)}
}

func termExcluding(label, pattern, exclude string) Term {
	return Term{
		Label:   label,
		Re:      regexp.MustCompile(`(?i)` + pattern),
		Exclude: regexp.MustCompile(`(?i)` + exclude),
	}
}

// DefaultProfile is the trait used when none is given.
const DefaultProfile = "disease-resistance"

// devRLKExclude suppresses canonical developmental LRR-RLKs (hormone/meristem/
// organogenesis receptors) so they are not scored as immune PRRs.
const devRLKExclude = `\b(BRI1|BRL[1-3]|CLV1|CLAVATA\d*|BAM[1-3]|ERECTA|ERL[12]|HAESA|HSL[12]|TMK[1-4]|GSO[12]|PSKR[12]|PXY|TDR|EMS1|STRUBBELIG|FEI[12]|RGFR\d*|MIK2)\b|brassinosteroid insensitive|phytosulfokine`

var profiles = map[string]Profile{
	"disease-resistance": {
		Name:        "disease-resistance",
		Description: "Disease resistance: NLRs, PRRs, tandem kinases, Pfam/InterPro immune domains, and susceptibility (S) genes",
		Strong: []Term{
			// NLRs (intracellular immune receptors, including Pfam/InterPro NB-ARC, TIR, RPW8 domains)
			termExcluding("NLR",
				`\bNBS-LRR\b|\bNB-ARC\b|\bNLRs?\b|\b(TIR|CC|RPW8)-NBS\b|\bNBS[- ](type|domain)\b|nucleotide-binding site[- ]leucine-rich repeat|\bRPW8\b|\bPF00931\b|\bIPR002182\b|\bPF01582\b|\bIPR000157\b|\bPF05659\b|\bIPR008808\b`,
				`nijmegen|DNA repair|\bMRE11\b|\bRAD50\b|\bNBS1\b`),
			termExcluding("disease resistance protein",
				`disease resistance (protein|gene)|(TMV|late blight|powdery mildew|downy mildew|rust|blast|bacterial blight|fusarium|verticillium) resistance (protein|gene)|\bRPP\d+\b|\bRRS1\b|\bMLA\d*\b|\bPI-?TA\b|\bLR10\b|\bLR21\b|\bSR3[35]\b|\bCF-[2459]\b|\bVE[12]\b|\bXA2[16]\b`,
				`ribosom`),
			termExcluding("RGA",
				`resistance gene analog|\bRGA[1-9]\d*\b|\bRGA-?like\b`,
				`DELLA|gibberellin|repressor of ga1|G-protein|heterotrimeric`),
			term("RPM1", `\bRPM1\b`),
			term("ZAR1", `\bZAR1\b`),
			// Tandem kinase resistance proteins (WTK / TKP, e.g. Yr15, Sr60, Rpg1, Pm24)
			term("tandem kinase (WTK)", `tandem kinase|wheat tandem kinase|\bWTK\d*\b|kinase-pseudokinase`),
			// Pattern-recognition receptors (excluding canonical developmental LRR-RLKs)
			termExcluding("LRR-RLK",
				`\bLRR-RLKs?\b|leucine-rich repeat receptor-like (serine/threonine-)?(protein )?kinase|\bLRR receptor-like|\bFLS2\b|\bEFR\b|\bSOBIR1\b|\bBAK1\b|(PF00069|PF07714|IPR000719).*(PF00560|PF13855|PF13516|IPR001611|IPR032675)|(PF00560|PF13855|PF13516|IPR001611|IPR032675).*(PF00069|PF07714|IPR000719)`,
				devRLKExclude),
			termExcluding("RLP",
				`leucine-rich repeat receptor-like protein|receptor-like protein \d+|\bRLP\d+\b`,
				`ribosom|RNA-binding|R-loop|replication`),
			term("LysM receptor",
				`lysm (domain[- ])?(containing )?receptor-like (protein )?kinase|\bLYK\d+\b|\bCERK1\b|\bLYM\d+\b|\bCEBiP\b|(PF01476|IPR018392).*(PF00069|PF07714|IPR000719|kinase)|(PF00069|PF07714|IPR000719|kinase).*(PF01476|IPR018392)`),
			// Susceptibility (S) genes: loss of function gives (usually recessive) resistance
			term("S-gene:MLO", `\bMLO\d*\b|mildew locus O|\bPF03094\b|\bIPR004326\b`),
			term("S-gene:eIF4E/4G", `\beIF\(?iso\)?4[EG]\b|initiation factor (\(?iso\)?)?4[EG]\b`),
			term("S-gene:DMR6", `\bDMR6\b|downy mildew resistance 6|\bDLO[12]\b`),
			term("S-gene:SWEET", `\bSWEET\d*\b|\bXa13\b|\bOs8N3\b|\bXa25\b`),
			term("S-gene:PMR/EDR/DND", `\bPMR[456]\b|powdery mildew resistant [456]|\bEDR1\b|\bDND1\b|\bxa5\b`),
		},
		Weak: []Term{
			termExcluding("PR protein",
				`pathogenesis-related|\bPR-?(1[0-7]|[1-9])[a-z]?\b`,
				`proline-rich|proteasome|ribosom|phosphoribosyl|pyruvate|plastid|progesterone|peptidyl`),
			term("thaumatin", `thaumatin`),
			term("chitinase", `chitinase`),
			term("glucanase", `glucanase|glucan endo-1,3-beta|\(1->3\)-beta-glucan endohydrolase`),
			term("peroxidase", `\bperoxidase`),
			term("lipoxygenase", `lipoxygenase`),
			term("defensin", `defensin`),
			term("RBOH", `respiratory burst oxidase`),
			term("CDR1", `\bCDR1\b`),
			term("subtilisin", `subtilisin`),
			term("PGIP", `polygalacturonase inhibitor|\bPGIP\d*\b`),
			term("dirigent", `dirigent|disease resistance response`),
			term("immune signalling", `\bEDS1\b|\bPAD4\b|\bNDR1\b|\bNPR\d\b`),
			term("WAK", `wall-associated (receptor )?kinase|\bWAKL?\d+\b`),
			term("LecRLK", `lectin[- ]receptor[- ]like.*kinase|\bLecRLKs?\b|G-type lectin S-receptor-like|L-type lectin-domain containing receptor kinase`),
			term("CRK", `cysteine-rich receptor-like (protein )?kinase|\bCRK\d+\b`),
			term("defence transporter", `\bLr34\b|\bYr18\b|\bLr67\b|\bYr46\b|\bPEN3\b|\bPDR8\b|\bABCG36\b`),
			termExcluding("receptor-like kinase", `receptor-like (serine/threonine-)?(protein )?kinase`, devRLKExclude),
		},
		TF: []Term{
			term("WRKY", `\bWRKY\d*\b`),
			term("MYB", `\bMYB\d*\b|\bMYB-?(like|related)\b|myb transcription factor`),
			term("NAC", `\bNAC\d*\b|\bNAC domain`),
			term("bHLH", `\bbHLH\d*\b`),
			term("bZIP", `\bbZIP\d*\b|basic leucine zipper`),
			term("AP2/ERF", `\bAP2\b|\bERF\d*\b|ethylene-responsive transcription factor`),
			term("transcription factor", `transcription factor`),
		},
	},
}

// GetProfile returns the built-in profile with the given name.
func GetProfile(name string) (Profile, error) {
	if p, ok := profiles[name]; ok {
		return p, nil
	}
	return Profile{}, fmt.Errorf("unknown trait profile %q (available: %s)", name, strings.Join(ProfileNames(), ", "))
}

// ProfileNames lists the built-in profiles, sorted.
func ProfileNames() []string {
	names := make([]string, 0, len(profiles))
	for n := range profiles {
		names = append(names, n)
	}
	sort.Strings(names)
	return names
}

// matchTerms returns the labels of every term whose pattern occurs in desc
// (and whose optional Exclude pattern does not match).
func matchTerms(terms []Term, desc string) []string {
	var hits []string
	for _, t := range terms {
		if t.Re.MatchString(desc) && (t.Exclude == nil || !t.Exclude.MatchString(desc)) {
			hits = append(hits, t.Label)
		}
	}
	return hits
}
