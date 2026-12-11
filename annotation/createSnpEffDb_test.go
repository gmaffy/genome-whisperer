package annotation

import (
	"compress/gzip"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func writeGff(t *testing.T, name string, lines ...string) string {
	t.Helper()
	path := filepath.Join(t.TempDir(), name)
	body := strings.Join(append([]string{"##gff-version 3"}, lines...), "\n") + "\n"
	f, err := os.Create(path)
	if err != nil {
		t.Fatal(err)
	}
	if strings.HasSuffix(name, ".gz") {
		zw := gzip.NewWriter(f)
		zw.Write([]byte(body))
		zw.Close()
	} else {
		f.WriteString(body)
	}
	f.Close()
	return path
}

func mustIndex(t *testing.T, gff string) *gffIndex {
	t.Helper()
	idx, err := readGffIndex(gff)
	if err != nil {
		t.Fatal(err)
	}
	return idx
}

type headerCase struct {
	name, header, want string
	ok                 bool
}

func checkHeaders(t *testing.T, aliases map[string]txAlias, cases []headerCase) {
	t.Helper()
	for _, c := range cases {
		t.Run(c.name, func(t *testing.T) {
			got, ok := headerTranscriptID(c.header, aliases)
			if got != c.want || ok != c.ok {
				t.Errorf("headerTranscriptID(%q) = %q, %v; want %q, %v", c.header, got, ok, c.want, c.ok)
			}
		})
	}
}

func TestHeaderTranscriptIDPhytozomeAndGWH(t *testing.T) {
	phyto := mustIndex(t, writeGff(t, "phyto.gff3",
		"Chr01\tphytozomev13\tgene\t1\t900\t.\t+\t.\tID=Phvul.001G000400.v2.1;Name=Phvul.001G000400",
		"Chr01\tphytozomev13\tmRNA\t1\t900\t.\t+\t.\tID=Phvul.001G000400.1.v2.1;Name=Phvul.001G000400.1;Parent=Phvul.001G000400.v2.1",
		"Chr01\tphytozomev13\tCDS\t1\t900\t.\t+\t0\tID=Phvul.001G000400.1.v2.1.CDS.1;Parent=Phvul.001G000400.1.v2.1",
	))
	checkHeaders(t, phyto.txAliases, []headerCase{
		{"already snpEff's name", "Phvul.001G000400.1.v2.1 some description", "", false},
		{"Phytozome ID= key", "Phvul.001G000400.1 pacid=37102 transcript=Phvul.001G000400.1 locus=Phvul.001G000400 ID=Phvul.001G000400.1.v2.1 annot-version=v2.1", "Phvul.001G000400.1.v2.1", true},
		{"nothing resolves", "unknown.1 locus=nope", "", false},
		{"empty header", "", "", false},
	})

	gwh := mustIndex(t, writeGff(t, "gwh.gff.gz",
		"GWHHOJH00000001.1\tGWH\tgene\t14315\t16355\t.\t-\t.\tID=Cpep01G0000100;Accession=GWHGHOJH000001.1",
		"GWHHOJH00000001.1\tGWH\tmRNA\t14315\t16355\t.\t-\t.\tID=Cpep01G0000100.1;Accession=GWHTHOJH000001.1;Parent=Cpep01G0000100",
		"GWHHOJH00000001.1\tGWH\tCDS\t14315\t14928\t.\t-\t0\tID=Cpep01G0000100.1.cds1;Parent=Cpep01G0000100.1",
	))
	if len(gwh.parentRename) != 0 {
		t.Errorf("GWH needs no Parent= rewrite, got %v", gwh.parentRename)
	}
	checkHeaders(t, gwh.txAliases, []headerCase{
		{"GWH CDS named by accession", "GWHTHOJH000001.1\tProtein=GWHPHOJH000001.1\tGene=GWHGHOJH000001.1\tPosition=GWHHOJH00000001.1: 14315-14928: -\tOriID=Cpep01G0000100.1", "Cpep01G0000100.1", true},
		{"GWH protein named by protein accession", "GWHPHOJH000001.1\tmRNA=GWHTHOJH000001.1\tGene=GWHGHOJH000001.1\tOriTrascriptID=Cpep01G0000100.1", "Cpep01G0000100.1", true},
	})
}

// Ensembl: ID=transcript:X with transcript_id=X. snpEff names the transcript
// X but its exons point at transcript:X, so Parent= must be rewritten.
func TestEnsemblGffParentsAndHeaders(t *testing.T) {
	gff := writeGff(t, "ens.gff3.gz",
		"C1\tbrad\tgene\t1449\t2000\t.\t-\t.\tID=gene:Bo1g001000;biotype=protein_coding;gene_id=Bo1g001000",
		"C1\tbrad\tmRNA\t1449\t2000\t.\t-\t.\tID=transcript:Bo1g001000.1;Parent=gene:Bo1g001000;biotype=protein_coding;transcript_id=Bo1g001000.1",
		"C1\tbrad\texon\t1449\t2000\t.\t-\t.\tParent=transcript:Bo1g001000.1;Name=Bo1g001000.1_exon_1",
		"C1\tbrad\tCDS\t1449\t2000\t.\t-\t0\tID=CDS:Bo1g001000.1;Parent=transcript:Bo1g001000.1;protein_id=Bo1g001000.1",
	)
	idx := mustIndex(t, gff)
	want := map[string]string{"gene:Bo1g001000": "Bo1g001000", "transcript:Bo1g001000.1": "Bo1g001000.1"}
	for k, v := range want {
		if idx.parentRename[k] != v {
			t.Errorf("parentRename[%q] = %q, want %q", k, idx.parentRename[k], v)
		}
	}
	checkHeaders(t, idx.txAliases, []headerCase{
		{"Ensembl CDS already transcript_id", "Bo1g001000.1 cds chromosome:BOL:C1:1449:2000:-1 gene:Bo1g001000", "", false},
	})

	staged := filepath.Join(t.TempDir(), "genes.gff.gz")
	n, err := stageGff(gff, staged, idx)
	if err != nil {
		t.Fatal(err)
	}
	if n != 3 {
		t.Errorf("rewrote %d lines, want 3 (mRNA, exon, CDS)", n)
	}
	got := readAllMaybeGz(t, staged)
	for _, s := range []string{
		"ID=transcript:Bo1g001000.1;Parent=Bo1g001000;",
		"\tParent=Bo1g001000.1;Name=Bo1g001000.1_exon_1",
		"ID=CDS:Bo1g001000.1;Parent=Bo1g001000.1;protein_id",
	} {
		if !strings.Contains(got, s) {
			t.Errorf("staged GFF lacks %q:\n%s", s, got)
		}
	}
}

// NCBI: ID=rna-XM_1 with transcript_id=XM_1; CDS FASTA records are
// lcl|..._cds_XP_..., proteins XP_...; both resolve through protein_id.
func TestNCBIHeaders(t *testing.T) {
	idx := mustIndex(t, writeGff(t, "ncbi.gff",
		"chr1\tGnomon\tgene\t55\t900\t.\t+\t.\tID=gene-LOC107853509;Name=LOC107853509;gene=LOC107853509",
		"chr1\tGnomon\tmRNA\t55\t900\t.\t+\t.\tID=rna-XM_047403299.1;Parent=gene-LOC107853509;transcript_id=XM_047403299.1",
		"chr1\tGnomon\texon\t55\t900\t.\t+\t.\tID=exon-XM_047403299.1-1;Parent=rna-XM_047403299.1;transcript_id=XM_047403299.1",
		"chr1\tGnomon\tCDS\t56\t900\t.\t+\t0\tID=cds-XP_047259255.1;Parent=rna-XM_047403299.1;protein_id=XP_047259255.1",
	))
	if idx.parentRename["rna-XM_047403299.1"] != "XM_047403299.1" {
		t.Errorf("parentRename = %v", idx.parentRename)
	}
	checkHeaders(t, idx.txAliases, []headerCase{
		{"NCBI cds_from_genomic", "lcl|NC_061111.1_cds_XP_047259255.1_1 [gene=LOC107853509] [protein=calpain-type cysteine protease DEK1] [protein_id=XP_047259255.1] [location=56..900] [gbkey=CDS]", "XM_047403299.1", true},
		{"NCBI protein.faa", "XP_047259255.1 calpain-type cysteine protease DEK1 [Capsicum annuum]", "XM_047403299.1", true},
	})
}

// ITAG: ID=mRNA:X and no transcript_id, so snpEff's name keeps the prefix
// and the bare FASTA record names are mapped onto it.
func TestITAGPrefixedIDs(t *testing.T) {
	idx := mustIndex(t, writeGff(t, "itag.gff",
		"SL4.0ch00\tmaker\tgene\t83863\t84177\t.\t+\t.\tID=gene:Solyc00g160260.1;Name=Solyc00g160260.1",
		"SL4.0ch00\tmaker\tmRNA\t83863\t84177\t.\t+\t.\tID=mRNA:Solyc00g160260.1.1;Parent=gene:Solyc00g160260.1",
		"SL4.0ch00\tmaker\tCDS\t83863\t84043\t.\t+\t0\tID=CDS:Solyc00g160260.1.1.1;Parent=mRNA:Solyc00g160260.1.1",
	))
	if len(idx.parentRename) != 0 {
		t.Errorf("ITAG needs no Parent= rewrite, got %v", idx.parentRename)
	}
	checkHeaders(t, idx.txAliases, []headerCase{
		{"bare ITAG record", "Solyc00g160260.1.1 Homeobox leucine-zipper protein (AHRD V3.11 *-* tr|Q8H963|Q8H963_ZINVI)", "mRNA:Solyc00g160260.1.1", true},
	})
}

// Records named by gene ID resolve only for genes with a single transcript.
func TestGeneNamedRecords(t *testing.T) {
	idx := mustIndex(t, writeGff(t, "jzs.gff3",
		"C01\tEVM\tgene\t2364\t3486\t.\t+\t.\tID=BolC01g000010.2J;",
		"C01\tEVM\tmRNA\t2364\t3486\t.\t+\t.\tID=BolC01g000010.2J.m1;Parent=BolC01g000010.2J;",
		"C01\tEVM\tgene\t5000\t6000\t.\t+\t.\tID=BolC01g000020.2J;",
		"C01\tEVM\tmRNA\t5000\t6000\t.\t+\t.\tID=BolC01g000020.2J.m1;Parent=BolC01g000020.2J;",
		"C01\tEVM\tmRNA\t5000\t5800\t.\t+\t.\tID=BolC01g000020.2J.m2;Parent=BolC01g000020.2J;",
	))
	checkHeaders(t, idx.txAliases, []headerCase{
		{"single-transcript gene", "BolC01g000010.2J\tC01", "BolC01g000010.2J.m1", true},
		{"two-transcript gene stays", "BolC01g000020.2J\tC01", "", false},
		{"transcript ID wins over gene", "BolC01g000020.2J.m2 BolC01g000020.2J\tC01", "", false},
	})
}

func TestStageGffCopiesUnchangedWhenNothingToRename(t *testing.T) {
	gff := writeGff(t, "w.gff3",
		"Chr01\tEVM\tgene\t1\t9\t.\t+\t.\tID=g1",
		"Chr01\tEVM\tmRNA\t1\t9\t.\t+\t.\tID=g1.1;Parent=g1",
	)
	idx := mustIndex(t, gff)
	staged := filepath.Join(t.TempDir(), "genes.gff")
	if n, err := stageGff(gff, staged, idx); err != nil || n != 0 {
		t.Fatalf("stageGff = %d, %v", n, err)
	}
	if readAllMaybeGz(t, staged) != readAllMaybeGz(t, gff) {
		t.Error("staged GFF differs from source")
	}
}

// GWH GFFs open with #OriSeqID= comments, which make snpEff read no features:
// the staged copy gets ##gff-version 3 first and is otherwise unchanged.
func TestStageGffAddsVersionHeaderBeforeLeadingComments(t *testing.T) {
	src := "#OriSeqID=Chr01\tAccession=GWHGICJ00000001.1\n" +
		"GWHGICJ00000001.1\tEVM\tgene\t1\t9\t.\t-\t.\tID=Cmos01G0000100\n" +
		"GWHGICJ00000001.1\tEVM\tmRNA\t1\t9\t.\t-\t.\tID=Cmos01G0000100.1;Parent=Cmos01G0000100\n"
	gff := filepath.Join(t.TempDir(), "gwh.gff3") // not writeGff: it puts ##gff-version 3 first
	if err := os.WriteFile(gff, []byte(src), 0o644); err != nil {
		t.Fatal(err)
	}
	idx := mustIndex(t, gff)
	staged := filepath.Join(t.TempDir(), "genes.gff.gz")
	if n, err := stageGff(gff, staged, idx); err != nil || n != 0 {
		t.Fatalf("stageGff = %d, %v", n, err)
	}
	if got, want := readAllMaybeGz(t, staged), "##gff-version 3\n"+src; got != want {
		t.Errorf("staged GFF:\n%s\nwant:\n%s", got, want)
	}
}

// A bgzipped GFF is several gzip members back to back. snpEff reads only the
// first, so stageGff must write the whole GFF as a single member.
func TestStageGffWritesBgzipAsOneGzipMember(t *testing.T) {
	part1 := "##gff-version 3\nchr1\tEVM\tgene\t1\t9\t.\t+\t.\tID=g1\n" +
		"chr1\tEVM\tmRNA\t1\t9\t.\t+\t.\tID=g1.1;Parent=g1\n"
	part2 := "chr2\tEVM\tgene\t1\t9\t.\t+\t.\tID=g2\n" +
		"chr2\tEVM\tmRNA\t1\t9\t.\t+\t.\tID=g2.1;Parent=g2\n"
	gff := filepath.Join(t.TempDir(), "bgzf.gff3.gz")
	f, err := os.Create(gff)
	if err != nil {
		t.Fatal(err)
	}
	for _, part := range []string{part1, part2} {
		zw := gzip.NewWriter(f)
		if _, err := zw.Write([]byte(part)); err != nil {
			t.Fatal(err)
		}
		if err := zw.Close(); err != nil {
			t.Fatal(err)
		}
	}
	if err := f.Close(); err != nil {
		t.Fatal(err)
	}
	idx := mustIndex(t, gff)
	staged := filepath.Join(t.TempDir(), "genes.gff.gz")
	if _, err := stageGff(gff, staged, idx); err != nil {
		t.Fatal(err)
	}
	sf, err := os.Open(staged)
	if err != nil {
		t.Fatal(err)
	}
	defer sf.Close()
	zr, err := gzip.NewReader(sf)
	if err != nil {
		t.Fatal(err)
	}
	zr.Multistream(false) // read the way snpEff does: first member only
	first := new(strings.Builder)
	if _, err := io.Copy(first, zr); err != nil {
		t.Fatal(err)
	}
	if got, want := first.String(), part1+part2; got != want {
		t.Errorf("first gzip member of staged GFF:\n%s\nwant:\n%s", got, want)
	}
}

func readAllMaybeGz(t *testing.T, path string) string {
	t.Helper()
	rc, err := openMaybeGz(path)
	if err != nil {
		t.Fatal(err)
	}
	defer rc.Close()
	b := new(strings.Builder)
	buf := make([]byte, 1<<16)
	for {
		n, rErr := rc.Read(buf)
		b.Write(buf[:n])
		if rErr != nil {
			break
		}
	}
	return b.String()
}

func TestMaizeGDBProteinNames(t *testing.T) {
	idx := mustIndex(t, writeGff(t, "maize.gff3",
		"chr1\tNAM\tgene\t1\t900\t.\t+\t.\tID=Zm00001eb000010;biotype=protein_coding",
		"chr1\tNAM\tmRNA\t1\t900\t.\t+\t.\tID=Zm00001eb000010_T001;Parent=Zm00001eb000010;transcript_id=Zm00001eb000010_T001",
		"chr1\tNAM\tmRNA\t1\t900\t.\t+\t.\tID=Zm00001eb000010_T002;Parent=Zm00001eb000010;transcript_id=Zm00001eb000010_T002",
	))
	checkHeaders(t, idx.txAliases, []headerCase{
		{"protein _P001 is transcript _T001", "Zm00001eb000010_P001", "Zm00001eb000010_T001", true},
		{"protein _P002 is transcript _T002", "Zm00001eb000010_P002", "Zm00001eb000010_T002", true},
		{"no such transcript", "Zm00001eb000010_P003", "", false},
	})
}

func TestRenameToTranscriptIDs(t *testing.T) {
	gff := writeGff(t, "phyto.gff3",
		"Chr01\tphytozomev13\tgene\t1\t900\t.\t+\t.\tID=Phvul.001G000400.v2.1",
		"Chr01\tphytozomev13\tmRNA\t1\t900\t.\t+\t.\tID=Phvul.001G000400.1.v2.1;Parent=Phvul.001G000400.v2.1",
		"Chr01\tphytozomev13\tmRNA\t1\t900\t.\t+\t.\tID=Phvul.001G000500.1.v2.1;Parent=Phvul.001G000400.v2.1",
	)
	dir := t.TempDir()
	src := filepath.Join(dir, "prot.fa")
	os.WriteFile(src, []byte(">Phvul.001G000400.1.p ID=Phvul.001G000400.1.v2.1\nMA\n"+
		">Phvul.001G000500.1.v2.1\nMC\n"+
		">orphan.1.p\nMD\n"), 0o644)
	dst := filepath.Join(dir, "renamed.fa")

	records, unresolved, err := RenameToTranscriptIDs(gff, src, dst)
	if err != nil {
		t.Fatal(err)
	}
	if records != 3 || unresolved != 1 {
		t.Errorf("records, unresolved = %d, %d; want 3, 1", records, unresolved)
	}
	got, _ := os.ReadFile(dst)
	want := ">Phvul.001G000400.1.v2.1\nMA\n>Phvul.001G000500.1.v2.1\nMC\n>orphan.1.p\nMD\n"
	if string(got) != want {
		t.Errorf("renamed FASTA:\n%s\nwant:\n%s", got, want)
	}
}
