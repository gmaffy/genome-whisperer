package utils

import (
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func touch(t *testing.T, path string) {
	t.Helper()
	if err := os.MkdirAll(filepath.Dir(path), 0o755); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(path, []byte("x\n"), 0o644); err != nil {
		t.Fatal(err)
	}
}

func TestResolveGenomeFiles(t *testing.T) {
	root := t.TempDir()
	g := filepath.Join(root, "pepper", "CM334")
	touch(t, filepath.Join(g, "assembly", "CM334.fa.gz"))
	touch(t, filepath.Join(g, "assembly", "CM334.fa"))
	touch(t, filepath.Join(g, "assembly", "CM334.dict"))
	ann := filepath.Join(g, "annotation")
	for _, f := range []string{
		"pepper_CM334_genes.gff3.gz", "pepper_CM334_cds.fasta.gz", "pepper_CM334_protein.fasta.gz",
		"pepper_CM334_gene_descriptions.txt", "PEPPERCM334_PRG_TOP_HITS.txt",
		// Look-alikes that must never be picked up.
		"PEPPER_PRG_TOP_HITS.txt", "CM334_genomic.gff.gz", "Pepper_gene_descriptions.txt",
	} {
		touch(t, filepath.Join(ann, f))
	}

	// Species and version are matched ignoring case; the files are named from
	// the directories as spelled on disk.
	got, err := ResolveGenomeFiles(root, "PEPPER", "cm334")
	if err != nil {
		t.Fatal(err)
	}
	want := GenomeFiles{
		Dir:       g,
		Species:   "pepper",
		Version:   "CM334",
		Reference: filepath.Join(g, "assembly", "CM334.fa"),
		GFF:       filepath.Join(ann, "pepper_CM334_genes.gff3.gz"),
		CDS:       filepath.Join(ann, "pepper_CM334_cds.fasta.gz"),
		Protein:   filepath.Join(ann, "pepper_CM334_protein.fasta.gz"),
		GeneDesc:  filepath.Join(ann, "pepper_CM334_gene_descriptions.txt"),
		PRG:       filepath.Join(ann, "PEPPERCM334_PRG_TOP_HITS.txt"),
	}
	if got != want {
		t.Errorf("ResolveGenomeFiles =\n%+v\nwant\n%+v", got, want)
	}
	if got.SnpEffDB() != "pepperCM334" {
		t.Errorf("SnpEffDB = %q, want pepperCM334", got.SnpEffDB())
	}
	if err := got.Require("reference", "gff", "cds", "protein", "gene-descriptions", "prg"); err != nil {
		t.Errorf("Require: %v", err)
	}
}

func TestResolveGenomeFilesMissingFiles(t *testing.T) {
	root := t.TempDir()
	touch(t, filepath.Join(root, "beans", "v2.1", "annotation", "beans_v2.1_genes.gff3.gz"))

	got, err := ResolveGenomeFiles(root, "beans", "v2.1")
	if err != nil {
		t.Fatal(err)
	}
	if got.Reference != "" || got.CDS != "" || got.PRG != "" || got.GeneDesc != "" {
		t.Errorf("missing files should be empty: %+v", got)
	}
	err = got.Require("gff", "cds", "prg")
	if err == nil {
		t.Fatal("Require should fail")
	}
	for _, name := range []string{"beans_v2.1_cds.fasta.gz", "BEANSV2.1_PRG_TOP_HITS.txt"} {
		if !strings.Contains(err.Error(), name) {
			t.Errorf("error %q does not name %s", err, name)
		}
	}
	if strings.Contains(err.Error(), "genes.gff3.gz") {
		t.Errorf("error %q names the GFF3, which exists", err)
	}
}

func TestResolveGenomeFilesErrors(t *testing.T) {
	root := t.TempDir()
	os.MkdirAll(filepath.Join(root, "pepper", "CM334"), 0o755)
	for _, tc := range []struct{ species, version, want string }{
		{"pepper", "", "--ref-version"},
		{"tomato", "v4.1", "no directory tomato"},
		{"pepper", "v9", "no directory v9"},
	} {
		_, err := ResolveGenomeFiles(root, tc.species, tc.version)
		if err == nil || !strings.Contains(err.Error(), tc.want) {
			t.Errorf("ResolveGenomeFiles(%q, %q) error = %v, want it to mention %q", tc.species, tc.version, err, tc.want)
		}
	}
}

func TestPrgTopHitsNameMatchesGetProtPrgTopHits(t *testing.T) {
	if got := PrgTopHitsName("pepper", "UCD10Xv1.1"); got != "PEPPERUCD10XV1.1_PRG_TOP_HITS.txt" {
		t.Errorf("PrgTopHitsName = %q", got)
	}
}
