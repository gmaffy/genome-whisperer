package utils

import (
	"fmt"
	"os"
	"path/filepath"
	"strings"
)

// The genome tree --genomes-dir points at:
//
//	<genomes>/<species>/<version>/assembly/<reference>.fa[.gz] (+ .dict)
//	<genomes>/<species>/<version>/annotation/<species>_<version>_genes.gff3.gz
//	                                        /<species>_<version>_cds.fasta.gz
//	                                        /<species>_<version>_protein.fasta.gz
//	                                        /<species>_<version>_gene_descriptions.txt
//	                                        /<SPECIES><VERSION>_PRG_TOP_HITS.txt
//
// The GFF3, CDS and protein files are written by
// scripts/standardise-annotation.py, the PRG file by GetProtPrgTopHits. Only
// these exact names are looked up: nothing is guessed from other files.

// GenomeFiles are the standard files of one genome. A file that does not exist
// is "".
type GenomeFiles struct {
	Dir       string // <genomes>/<species>/<version>
	Species   string // the species directory's name, as spelled on disk
	Version   string // the version directory's name, as spelled on disk
	Reference string
	GFF       string
	CDS       string
	Protein   string
	GeneDesc  string
	PRG       string
}

// AnnotationDir is where the genome's annotation files live.
func (g GenomeFiles) AnnotationDir() string { return filepath.Join(g.Dir, "annotation") }

// SnpEffDB is the snpEff database name for the genome: species and version
// concatenated, the name CreateSnpEffDB gives the database it builds.
func (g GenomeFiles) SnpEffDB() string { return g.Species + g.Version }

// StandardName is the name of one of a genome's standard annotation files,
// e.g. StandardName("pepper", "CM334", "genes.gff3.gz").
func StandardName(species, version, suffix string) string {
	return species + "_" + version + "_" + suffix
}

// PrgTopHitsName is the name GetProtPrgTopHits gives its output: species and
// version concatenated, upper-cased.
func PrgTopHitsName(species, version string) string {
	return strings.ToUpper(species+version) + "_PRG_TOP_HITS.txt"
}

// Require returns an error naming every one of the given files (gff, cds,
// protein, reference, gene-descriptions, prg) the genome does not have.
func (g GenomeFiles) Require(what ...string) error {
	var missing []string
	for _, w := range what {
		path, want := g.lookup(w)
		if path == "" {
			missing = append(missing, want)
		}
	}
	if len(missing) == 0 {
		return nil
	}
	return fmt.Errorf("%s/%s is missing %s (standard GFF3, CDS and protein files are made by scripts/standardise-annotation.py, the PRG file by GetProtPrgTopHits)",
		g.Species, g.Version, strings.Join(missing, ", "))
}

func (g GenomeFiles) lookup(what string) (path, want string) {
	ann := "annotation/"
	switch what {
	case "reference":
		return g.Reference, "a reference FASTA in assembly/"
	case "gff":
		return g.GFF, ann + StandardName(g.Species, g.Version, "genes.gff3.gz")
	case "cds":
		return g.CDS, ann + StandardName(g.Species, g.Version, "cds.fasta.gz")
	case "protein":
		return g.Protein, ann + StandardName(g.Species, g.Version, "protein.fasta.gz")
	case "gene-descriptions":
		return g.GeneDesc, ann + StandardName(g.Species, g.Version, "gene_descriptions.txt")
	case "prg":
		return g.PRG, ann + PrgTopHitsName(g.Species, g.Version)
	}
	panic("GenomeFiles: unknown file kind " + what)
}

// ResolveGenomeFiles finds the standard files of one genome under genomesDir.
// species and version are matched to the directory names ignoring case. It is
// an error only when the genome's directory is not there; missing files are
// left "" for the caller to Require or skip.
func ResolveGenomeFiles(genomesDir, species, version string) (GenomeFiles, error) {
	if genomesDir == "" || species == "" || version == "" {
		return GenomeFiles{}, fmt.Errorf("finding a genome's files needs --genomes-dir, --species and --ref-version")
	}
	spName, err := findDirFold(genomesDir, species)
	if err != nil {
		return GenomeFiles{}, fmt.Errorf("species %q: %w", species, err)
	}
	verName, err := findDirFold(filepath.Join(genomesDir, spName), version)
	if err != nil {
		return GenomeFiles{}, fmt.Errorf("version %q of %s: %w", version, spName, err)
	}

	g := GenomeFiles{
		Dir:     filepath.Join(genomesDir, spName, verName),
		Species: spName,
		Version: verName,
	}
	g.Reference, _ = assemblyFiles(filepath.Join(g.Dir, "assembly"))

	file := func(name string) string {
		p := filepath.Join(g.AnnotationDir(), name)
		if info, sErr := os.Stat(p); sErr == nil && !info.IsDir() {
			return p
		}
		return ""
	}
	g.GFF = file(StandardName(spName, verName, "genes.gff3.gz"))
	g.CDS = file(StandardName(spName, verName, "cds.fasta.gz"))
	g.Protein = file(StandardName(spName, verName, "protein.fasta.gz"))
	g.GeneDesc = file(StandardName(spName, verName, "gene_descriptions.txt"))
	g.PRG = file(PrgTopHitsName(spName, verName))
	return g, nil
}

// findDirFold returns the name of the directory in parent whose name equals
// name ignoring case, preferring an exact match.
func findDirFold(parent, name string) (string, error) {
	entries, err := os.ReadDir(parent)
	if err != nil {
		return "", err
	}
	var matches []string
	for _, e := range entries {
		if !e.IsDir() {
			continue
		}
		if e.Name() == name {
			return name, nil
		}
		if strings.EqualFold(e.Name(), name) {
			matches = append(matches, e.Name())
		}
	}
	switch len(matches) {
	case 1:
		return matches[0], nil
	case 0:
		return "", fmt.Errorf("no directory %s in %s", name, parent)
	default:
		return "", fmt.Errorf("several directories in %s match %s ignoring case: %s", parent, name, strings.Join(matches, ", "))
	}
}

// assemblyFiles finds the reference FASTA and sequence dictionary in an
// assembly directory. A directory holding both forms is used uncompressed:
// GATK's recalibration tools refuse a block-compressed reference, and ReadDir
// order alone would pick whichever name sorts last.
func assemblyFiles(assemblyDir string) (fasta, dict string) {
	entries, err := os.ReadDir(assemblyDir)
	if err != nil {
		return "", ""
	}
	var gzFasta string
	for _, f := range entries {
		if f.IsDir() {
			continue
		}
		name := f.Name()
		switch {
		case IsBgzippedFasta(name):
			gzFasta = filepath.Join(assemblyDir, name)
		case IsFasta(name):
			fasta = filepath.Join(assemblyDir, name)
		case strings.HasSuffix(name, ".dict"):
			dict = filepath.Join(assemblyDir, name)
		}
	}
	if fasta == "" {
		fasta = gzFasta
	}
	return fasta, dict
}
