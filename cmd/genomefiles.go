package cmd

import (
	"fmt"
	"strings"

	"github.com/fatih/color"
	"github.com/gmaffy/genome-whisperer/annotation"
	"github.com/gmaffy/genome-whisperer/utils"
	"github.com/spf13/cobra"
)

// Genome file lookup, shared by every command that takes a reference or
// annotation file. When --genomes-dir is given, the files a command needs come
// from <genomes-dir>/<species>/<ref-version>/ (see utils.ResolveGenomeFiles),
// and a file flag given on the command line still wins.

// genomeFiles looks up the genome named by species and version when
// --genomes-dir is given. It returns nil, and no error, when it is not.
func genomeFiles(cmd *cobra.Command, species, version string) (*utils.GenomeFiles, error) {
	genomesDir, err := cmd.Flags().GetString("genomes-dir")
	if err != nil {
		return nil, err
	}
	if genomesDir == "" {
		return nil, nil
	}
	if species == "" || version == "" {
		return nil, fmt.Errorf("--genomes-dir needs --species and --ref-version to find the genome's files")
	}
	g, err := utils.ResolveGenomeFiles(genomesDir, species, version)
	if err != nil {
		return nil, fmt.Errorf("looking up the genome in %s: %w", genomesDir, err)
	}
	color.Green("Genome: %s\n", g.Dir)
	return &g, nil
}

// pickFile returns the file given on the command line or, when none was, the
// one found in the genome directory, saying which was used.
func pickFile(given, found, what string) string {
	if given != "" {
		if found != "" && given != found {
			color.Yellow("Using %s %s given on the command line, not %s\n", what, given, found)
		}
		return given
	}
	if found != "" {
		color.Green("Found %s: %s\n", what, found)
	}
	return found
}

// annotationInputs are the snpEff database and the optional PRG and gene
// description files the annotation commands add to a VCF.
type annotationInputs struct {
	db, desc, prg string
	// buildFrom is the genome to build db from when it is not built yet. It
	// is set only when db came from the genome lookup: a --database given on
	// the command line is never built.
	buildFrom *utils.GenomeFiles
}

// resolveAnnotationInputs reads --database, and with extras --prg and
// --gene-description-tsv, filling in from the genome lookup whatever was not
// given. A missing PRG or description file is a warning: that column is
// skipped.
func resolveAnnotationInputs(cmd *cobra.Command, species, version string, extras bool) (annotationInputs, error) {
	var in annotationInputs
	var err error
	if in.db, err = cmd.Flags().GetString("database"); err != nil {
		return in, err
	}
	in.db = strings.TrimSpace(in.db)
	if extras {
		if in.desc, err = cmd.Flags().GetString("gene-description-tsv"); err != nil {
			return in, err
		}
		if in.prg, err = cmd.Flags().GetString("prg"); err != nil {
			return in, err
		}
	}

	g, err := genomeFiles(cmd, species, version)
	if err != nil {
		return in, err
	}
	if g != nil {
		if in.db == "" {
			in.db = g.SnpEffDB()
			in.buildFrom = g
			color.Green("snpEff database: %s\n", in.db)
		}
		if extras {
			in.desc = pickFile(in.desc, g.GeneDesc, "gene descriptions")
			in.prg = pickFile(in.prg, g.PRG, "PRG hits")
			if in.desc == "" {
				color.Yellow("No gene descriptions for %s/%s (%s): the description column is skipped\n",
					g.Species, g.Version, utils.StandardName(g.Species, g.Version, "gene_descriptions.txt"))
			}
			if in.prg == "" {
				color.Yellow("No PRG hits for %s/%s (%s): the PRG columns are skipped. Make them with GetProtPrgTopHits\n",
					g.Species, g.Version, utils.PrgTopHitsName(g.Species, g.Version))
			}
		}
	}
	if in.db == "" {
		return in, fmt.Errorf("a snpEff database is required: pass --database, or --genomes-dir with --species and --ref-version")
	}
	return in, nil
}

// ensureDB builds the snpEff database from the genome's standard files when
// it came from the genome lookup and is not built yet.
func (in annotationInputs) ensureDB() error {
	g := in.buildFrom
	if g == nil {
		return nil
	}
	if err := g.Require("reference", "gff", "cds", "protein"); err != nil {
		return fmt.Errorf("cannot build snpEff database %s: %w", in.db, err)
	}
	if err := annotation.CreateCustomDb(g.Reference, g.Protein, g.CDS, g.Species, g.GFF, g.Version); err != nil {
		return fmt.Errorf("building snpEff database %s: %w", in.db, err)
	}
	return nil
}
