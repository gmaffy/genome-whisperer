package annotation

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"regexp"
	"strings"
)

// snpEff names a gene by its gene_id attribute and a transcript by its
// transcript_id attribute, falling back to ID only when those are absent, but
// it links every child feature to its parent through Parent=, which holds the
// parent's ID. Ensembl (ID=transcript:X;transcript_id=X) and NCBI
// (ID=rna-XM_1;transcript_id=XM_1) GFF3s have both, so snpEff cannot find the
// parent of any exon or CDS, invents a second transcript for each, and the CDS
// check fails. The helpers here work out the name snpEff will use for every
// gene and transcript, so the staged GFF3's Parent= values and the staged
// CDS/protein FASTA record names can be made to agree with it. Source files
// are never modified; only the copies in the snpEff data directory are.

var gffGeneTypes = map[string]bool{
	"gene": true, "pseudogene": true, "ncrna_gene": true, "protein_coding_gene": true,
	"transposable_element_gene": true,
}

var gffTranscriptTypes = map[string]bool{
	"mrna": true, "transcript": true, "ncrna": true, "lnc_rna": true, "lncrna": true,
	"trna": true, "rrna": true, "snrna": true, "snorna": true, "mirna": true,
	"pseudogenic_transcript": true, "primary_transcript": true, "misc_rna": true,
	"antisense_rna": true, "scrna": true, "srp_rna": true, "guide_rna": true,
	"telomerase_rna": true, "vault_rna": true, "y_rna": true,
	"rnase_mrp_rna": true, "rnase_p_rna": true,
}

// featurePrefix matches the feature-type prefixes Ensembl (transcript:,
// gene:), ITAG (mRNA:) and NCBI (rna-, gene-) put on GFF3 IDs but not on
// FASTA record names.
var featurePrefix = regexp.MustCompile(`(?i)^(transcript|mrna|rna|gene|cds|exon)[:-]`)

// maizeTranscript matches a MaizeGDB transcript name, Zm00001eb000010_T001,
// whose protein record is named Zm00001eb000010_P001.
var maizeTranscript = regexp.MustCompile(`^(.+)_T(\d+)$`)

func stripFeaturePrefix(id string) string {
	return featurePrefix.ReplaceAllString(id, "")
}

// Alias tiers, strongest first. A FASTA header resolving through several
// fields takes the strongest; an alias claimed by two transcripts in the same
// tier is dropped as ambiguous.
const (
	tierSnpEffName   = iota // the name snpEff gives the transcript
	tierGffID               // ID=, transcript_id=, Accession=
	tierStripped            // either of the above without a feature-type prefix
	tierProteinID           // protein_id= on the transcript's CDS (NCBI, Ensembl)
	tierMaizeProtein        // MaizeGDB: protein _P001 for transcript _T001
	tierSingleTxGene        // ID/gene_id of a gene with exactly one transcript
	numAliasTiers
)

type txAlias struct {
	name string // the snpEff transcript name
	tier int
}

// gffIndex is what CreateCustomDb needs to know about a GFF3 to stage it.
type gffIndex struct {
	// parentRename maps a gene or transcript ID to snpEff's name for it, for
	// the features where the two differ.
	parentRename map[string]string
	// txAliases maps every name a transcript is known by to snpEff's name.
	txAliases map[string]txAlias
	// transcripts is the number of transcript features read.
	transcripts int
}

func parseGffAttrs(col string) map[string]string {
	a := make(map[string]string)
	for _, kv := range strings.Split(col, ";") {
		k, v, ok := strings.Cut(strings.TrimSpace(kv), "=")
		if !ok || k == "" {
			continue
		}
		if _, seen := a[k]; !seen {
			a[k] = v
		}
	}
	return a
}

// readGffIndex reads a GFF3 (optionally gzipped) and works out snpEff's name
// for each gene and transcript and every alias a FASTA record may use for it.
func readGffIndex(gff string) (*gffIndex, error) {
	rc, err := openMaybeGz(gff)
	if err != nil {
		return nil, err
	}
	defer rc.Close()

	type txRec struct{ id, name, acc, tid, gene string }
	var txs []txRec
	geneName := make(map[string]string) // gene ID -> snpEff name
	proteinTx := make(map[string]map[string]bool)

	sc := bufio.NewScanner(rc)
	sc.Buffer(make([]byte, 0, 1024*1024), 16*1024*1024)
	for sc.Scan() {
		line := sc.Text()
		if strings.HasPrefix(line, "##FASTA") {
			break
		}
		if len(line) == 0 || line[0] == '#' {
			continue
		}
		cols := strings.Split(line, "\t")
		if len(cols) < 9 {
			continue
		}
		typ := strings.ToLower(cols[2])
		switch {
		case gffGeneTypes[typ]:
			a := parseGffAttrs(cols[8])
			if id := a["ID"]; id != "" {
				name := id
				if g := a["gene_id"]; g != "" {
					name = g
				}
				geneName[id] = name
			}
		case gffTranscriptTypes[typ]:
			a := parseGffAttrs(cols[8])
			id := a["ID"]
			if id == "" {
				continue
			}
			name := id
			if t := a["transcript_id"]; t != "" {
				name = t
			}
			gene, _, _ := strings.Cut(a["Parent"], ",")
			txs = append(txs, txRec{id: id, name: name, acc: a["Accession"], tid: a["transcript_id"], gene: gene})
		case typ == "cds":
			a := parseGffAttrs(cols[8])
			pid := a["protein_id"]
			if pid == "" {
				continue
			}
			for _, p := range strings.Split(a["Parent"], ",") {
				if p == "" {
					continue
				}
				if proteinTx[pid] == nil {
					proteinTx[pid] = make(map[string]bool)
				}
				proteinTx[pid][p] = true
			}
		}
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}

	idx := &gffIndex{
		parentRename: make(map[string]string),
		txAliases:    make(map[string]txAlias),
		transcripts:  len(txs),
	}
	for id, name := range geneName {
		if id != name {
			idx.parentRename[id] = name
		}
	}

	// Candidates per tier: alias -> set of snpEff transcript names.
	tiers := make([]map[string]map[string]bool, numAliasTiers)
	for i := range tiers {
		tiers[i] = make(map[string]map[string]bool)
	}
	add := func(tier int, alias, name string) {
		if alias == "" {
			return
		}
		if tiers[tier][alias] == nil {
			tiers[tier][alias] = make(map[string]bool)
		}
		tiers[tier][alias][name] = true
	}

	txName := make(map[string]string, len(txs)) // transcript ID -> snpEff name
	perGene := make(map[string][]string)
	for _, t := range txs {
		txName[t.id] = t.name
		if t.id != t.name {
			idx.parentRename[t.id] = t.name
		}
		add(tierSnpEffName, t.name, t.name)
		add(tierGffID, t.id, t.name)
		add(tierGffID, t.tid, t.name)
		add(tierGffID, t.acc, t.name)
		add(tierStripped, stripFeaturePrefix(t.id), t.name)
		add(tierStripped, stripFeaturePrefix(t.name), t.name)
		if m := maizeTranscript.FindStringSubmatch(t.name); m != nil {
			add(tierMaizeProtein, m[1]+"_P"+m[2], t.name)
		}
		if t.gene != "" {
			perGene[t.gene] = append(perGene[t.gene], t.name)
		}
	}
	for pid, parents := range proteinTx {
		for p := range parents {
			if name, ok := txName[p]; ok {
				add(tierProteinID, pid, name)
			}
		}
	}
	for gene, names := range perGene {
		if len(names) != 1 {
			continue
		}
		add(tierSingleTxGene, gene, names[0])
		add(tierSingleTxGene, geneName[gene], names[0])
		add(tierSingleTxGene, stripFeaturePrefix(gene), names[0])
	}

	for tier, cands := range tiers {
		for alias, names := range cands {
			if len(names) != 1 {
				continue // ambiguous within this tier
			}
			if _, taken := idx.txAliases[alias]; taken {
				continue // a stronger tier already claimed it
			}
			for name := range names {
				idx.txAliases[alias] = txAlias{name: name, tier: tier}
			}
		}
	}
	return idx, nil
}

// headerTranscriptID resolves a FASTA header to snpEff's name for the
// transcript it belongs to. It tries the record name and the value of every
// key=value field (NCBI's [key=value] brackets included) and keeps the
// strongest match. ok is false when the record name already is that name, or
// when nothing resolves; the header is left alone either way.
func headerTranscriptID(header string, aliases map[string]txAlias) (id string, ok bool) {
	fields := strings.Fields(header)
	if len(fields) == 0 {
		return "", false
	}
	var best txAlias
	found := false
	consider := func(k string) {
		if a, known := aliases[k]; known && (!found || a.tier < best.tier) {
			best, found = a, true
		}
	}
	consider(fields[0])
	for _, f := range fields[1:] {
		if _, v, isKV := strings.Cut(strings.Trim(f, "[]"), "="); isKV {
			consider(v)
		}
	}
	if !found || best.name == fields[0] {
		return "", false
	}
	return best.name, true
}

// createMaybeGz creates dst, gzip-compressed when it ends in .gz. The returned
// close function flushes and closes every layer and reports the first error.
// copyForSnpEff copies src to dst. A gzipped src is decompressed and written
// again as a single-member gzip, because snpEff reads only the first member of
// a multi-member (bgzip) file; see stageGff.
func copyForSnpEff(src, dst string) error {
	if !strings.HasSuffix(src, ".gz") {
		return CopyFile(src, dst)
	}
	rc, err := openMaybeGz(src)
	if err != nil {
		return fmt.Errorf("opening %s: %w", src, err)
	}
	defer rc.Close()
	bw, closeAll, err := createMaybeGz(dst)
	if err != nil {
		return err
	}
	if _, err := io.Copy(bw, rc); err != nil {
		closeAll()
		return fmt.Errorf("copying %s: %w", src, err)
	}
	return closeAll()
}

func createMaybeGz(dst string) (*bufio.Writer, func() error, error) {
	out, err := os.Create(dst)
	if err != nil {
		return nil, nil, fmt.Errorf("creating %s: %w", dst, err)
	}
	var w io.Writer = out
	var zw *gzip.Writer
	if strings.HasSuffix(dst, ".gz") {
		zw = gzip.NewWriter(out)
		w = zw
	}
	bw := bufio.NewWriterSize(w, 1<<20)
	closeAll := func() error {
		errs := []error{bw.Flush()}
		if zw != nil {
			errs = append(errs, zw.Close())
		}
		errs = append(errs, out.Close())
		for _, e := range errs {
			if e != nil {
				return e
			}
		}
		return nil
	}
	return bw, closeAll, nil
}

// rewriteParents replaces each Parent= value that has a rename.
func rewriteParents(attrs string, rename map[string]string) (string, bool) {
	parts := strings.Split(attrs, ";")
	changed := false
	for i, p := range parts {
		trimmed := strings.TrimLeft(p, " ")
		v, isParent := strings.CutPrefix(trimmed, "Parent=")
		if !isParent {
			continue
		}
		ps := strings.Split(v, ",")
		hit := false
		for j, x := range ps {
			if n, ok := rename[x]; ok {
				ps[j] = n
				hit = true
			}
		}
		if hit {
			parts[i] = p[:len(p)-len(trimmed)] + "Parent=" + strings.Join(ps, ",")
			changed = true
		}
	}
	return strings.Join(parts, ";"), changed
}

// gffNeedsVersionHeader reports whether a GFF3 opens with a comment line that
// is not ##gff-version. snpEff (5.4c) then reads no features at all ("0
// markers added"), as with GWH GFFs that start with #OriSeqID= lines; a file
// that opens with ##gff-version or with a feature line reads fine.
func gffNeedsVersionHeader(path string) (bool, error) {
	rc, err := openMaybeGz(path)
	if err != nil {
		return false, fmt.Errorf("opening %s: %w", path, err)
	}
	defer rc.Close()
	first, err := bufio.NewReader(rc).ReadString('\n')
	if err != nil && err != io.EOF {
		return false, fmt.Errorf("reading %s: %w", path, err)
	}
	return strings.HasPrefix(first, "#") && !strings.HasPrefix(first, "##gff-version"), nil
}

// stageGff copies a GFF3 into the snpEff data directory, pointing every
// Parent= at snpEff's name for the parent, and putting ##gff-version 3 first
// when the file opens with another comment (see gffNeedsVersionHeader). With
// neither to do it is a byte-for-byte copy.
func stageGff(src, dst string, idx *gffIndex) (rewritten int, err error) {
	addHeader, err := gffNeedsVersionHeader(src)
	if err != nil {
		return 0, err
	}
	// A byte-for-byte copy is only safe for plain text. snpEff stops reading a
	// multi-member gzip (bgzip, as the standard annotation files are) after the
	// first block, so a copied .gz builds a database from the first ~64 KB of
	// the GFF: a few hundred markers out of the whole genome, and no error.
	if len(idx.parentRename) == 0 && !addHeader && !strings.HasSuffix(src, ".gz") {
		return 0, CopyFile(src, dst)
	}
	rc, err := openMaybeGz(src)
	if err != nil {
		return 0, fmt.Errorf("opening %s: %w", src, err)
	}
	defer rc.Close()
	bw, closeAll, err := createMaybeGz(dst)
	if err != nil {
		return 0, err
	}
	if addHeader {
		if _, wErr := bw.WriteString("##gff-version 3\n"); wErr != nil {
			closeAll()
			return 0, wErr
		}
	}

	sc := bufio.NewScanner(rc)
	sc.Buffer(make([]byte, 0, 1024*1024), 16*1024*1024)
	inFasta := false
	for sc.Scan() {
		line := sc.Text()
		if !inFasta && strings.HasPrefix(line, "##FASTA") {
			inFasta = true
		}
		if !inFasta && len(line) > 0 && line[0] != '#' {
			if cols := strings.Split(line, "\t"); len(cols) >= 9 {
				if attrs, changed := rewriteParents(cols[8], idx.parentRename); changed {
					cols[8] = attrs
					line = strings.Join(cols, "\t")
					rewritten++
				}
			}
		}
		if _, wErr := bw.WriteString(line + "\n"); wErr != nil {
			closeAll()
			return rewritten, wErr
		}
	}
	if sErr := sc.Err(); sErr != nil {
		closeAll()
		return rewritten, sErr
	}
	return rewritten, closeAll()
}
