package annotation

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"

	"github.com/gmaffy/genome-whisperer/utils"
)

// snpEffPaths locates the snpEff install from the snpEff launcher on PATH and
// returns the install root and its config file. Symlinks are followed so
// wrapper links (e.g. Bioconda/Homebrew bin/snpEff -> ../share/snpeff/snpEff)
// resolve to the real installation whether snpEff.config sits beside the
// launcher or one directory above scripts/snpEff.
func snpEffPaths() (snpEffDir, configPath string, err error) {
	snpEffPath, err := exec.LookPath("snpEff")
	if err != nil {
		return "", "", fmt.Errorf("snpEff not found on PATH: %w", err)
	}
	return resolveSnpEffPaths(snpEffPath)
}

func resolveSnpEffPaths(snpEffPath string) (snpEffDir, configPath string, err error) {
	candidates := []string{snpEffPath}
	if resolved, rErr := filepath.EvalSymlinks(snpEffPath); rErr == nil && resolved != snpEffPath {
		candidates = append([]string{resolved}, candidates...)
	}
	var tried []string
	seen := make(map[string]bool)
	for _, p := range candidates {
		for _, dir := range []string{filepath.Dir(p), filepath.Dir(filepath.Dir(p))} {
			cfg := filepath.Join(dir, "snpEff.config")
			if seen[cfg] {
				continue
			}
			seen[cfg] = true
			if info, sErr := os.Stat(cfg); sErr == nil && !info.IsDir() {
				return dir, cfg, nil
			}
			tried = append(tried, cfg)
		}
	}
	return "", "", fmt.Errorf("snpEff config not found (checked %s)", strings.Join(tried, ", "))
}

// dbIsBuilt reports whether a database has actually been built, rather than
// merely declared in snpEff.config. A failed build leaves the config entry
// behind, so trusting "snpEff databases" alone would make a retry report
// success without building anything.
func dbIsBuilt(snpEffDir, db string) bool {
	_, err := os.Stat(filepath.Join(snpEffDir, "data", db, "snpEffectPredictor.bin"))
	return err == nil
}

// openMaybeGz opens a file and transparently decompresses it when gzipped.
func openMaybeGz(path string) (io.ReadCloser, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	if !strings.HasSuffix(path, ".gz") {
		return f, nil
	}
	zr, err := gzip.NewReader(f)
	if err != nil {
		f.Close()
		return nil, fmt.Errorf("reading gzip %s: %w", path, err)
	}
	return struct {
		io.Reader
		io.Closer
	}{zr, multiCloser{zr, f}}, nil
}

type multiCloser []io.Closer

func (m multiCloser) Close() error {
	var first error
	for _, c := range m {
		if err := c.Close(); err != nil && first == nil {
			first = err
		}
	}
	return first
}

// stageFasta copies a CDS or protein FASTA into the snpEff data directory,
// renaming each record to snpEff's name for its transcript.
//
// snpEff matches CDS and protein records to transcripts by record name only,
// so left alone every transcript of these sources fails its CDS and protein
// check and the build aborts:
//   - Phytozome: record Phvul.001G000400.1, GFF3 ID in an ID= key on the header
//   - GWH: records named by accession, GFF3 ID in OriID=/OriTrascriptID=
//   - Ensembl / ITAG: GFF3 IDs carry a transcript:/mRNA: prefix the records lack
//   - NCBI: CDS records lcl|..._cds_XP_..., proteins XP_..., matched via protein_id
//   - MaizeGDB: protein records _P001 for transcripts _T001
//   - gene-named records (e.g. BolC01g000010.2J) for single-transcript genes
//
// A record whose name is already snpEff's name, or that resolves to nothing,
// is copied unchanged.
func stageFasta(src, dst string, aliases map[string]txAlias) (renamed int, err error) {
	st, err := renameFasta(src, dst, aliases)
	return st.renamed, err
}

// fastaRenameStats counts what renameFasta did to a FASTA's records.
type fastaRenameStats struct {
	records    int // records read
	renamed    int // records given a new name
	unresolved int // records whose name matches no transcript and was left alone
}

// renameFasta is stageFasta with counts of every outcome.
func renameFasta(src, dst string, aliases map[string]txAlias) (st fastaRenameStats, err error) {
	rc, err := openMaybeGz(src)
	if err != nil {
		return st, fmt.Errorf("opening %s: %w", src, err)
	}
	defer rc.Close()
	bw, closeAll, err := createMaybeGz(dst)
	if err != nil {
		return st, err
	}

	sc := bufio.NewScanner(rc)
	sc.Buffer(make([]byte, 0, 1024*1024), 16*1024*1024)
	for sc.Scan() {
		line := sc.Text()
		if len(line) > 0 && line[0] == '>' {
			st.records++
			if id, ok := headerTranscriptID(line[1:], aliases); ok {
				line = ">" + id
				st.renamed++
			} else if name := firstField(line[1:]); aliases[name].name != name {
				st.unresolved++
			}
		}
		if _, wErr := bw.WriteString(line + "\n"); wErr != nil {
			closeAll()
			return st, wErr
		}
	}
	if sErr := sc.Err(); sErr != nil {
		closeAll()
		return st, sErr
	}
	return st, closeAll()
}

func firstField(s string) string {
	if f := strings.Fields(s); len(f) > 0 {
		return f[0]
	}
	return ""
}

// RenameToTranscriptIDs copies a CDS or protein FASTA to dst (gzipped when dst
// ends in .gz) with every record renamed to the name snpEff gives its
// transcript in gff, the same renaming CreateCustomDb does when it builds a
// database. It returns the number of records, and of those left unrenamed
// because no transcript in gff claims them.
func RenameToTranscriptIDs(gff, src, dst string) (records, unresolved int, err error) {
	idx, err := readGffIndex(gff)
	if err != nil {
		return 0, 0, fmt.Errorf("reading transcript IDs from %s: %w", gff, err)
	}
	st, err := renameFasta(src, dst, idx.txAliases)
	return st.records, st.unresolved, err
}

func CreateCustomDb(ref, prot, cds, species, gff, version string) error {
	snpEffDir, configPath, err := snpEffPaths()
	if err != nil {
		return err
	}

	db := fmt.Sprintf("%s%s", species, version)

	// ------------------------------ Already built? ------------------------------ //
	if dbIsBuilt(snpEffDir, db) {
		fmt.Printf("Database %s is already built. Nothing to do.\n\n", db)
		return nil
	}

	// --------------------------- Register in snpEff.config ----------------------- //
	// Skip when already present: a previous failed build leaves the entry behind
	// and appending again would give snpEff a duplicate genome.
	cfgBytes, err := os.ReadFile(configPath)
	if err != nil {
		return fmt.Errorf("reading snpEff config %s: %w", configPath, err)
	}
	entry := fmt.Sprintf("%s.genome", db)
	if !strings.Contains(string(cfgBytes), entry) {
		fmt.Printf("Adding %s to %s ...\n\n", entry, configPath)
		f, oErr := os.OpenFile(configPath, os.O_APPEND|os.O_WRONLY, 0644)
		if oErr != nil {
			return fmt.Errorf("opening snpEff config for append: %w", oErr)
		}
		_, wErr := fmt.Fprintf(f, "\n# %s genome, version %s\n%s : %s\n", species, db, entry, species)
		cErr := f.Close()
		if wErr != nil {
			return fmt.Errorf("writing snpEff config: %w", wErr)
		}
		if cErr != nil {
			return fmt.Errorf("closing snpEff config: %w", cErr)
		}
	} else {
		fmt.Printf("%s already declared in %s\n\n", entry, configPath)
	}

	// -------------------------------- Data directory ----------------------------- //
	dbDir := filepath.Join(snpEffDir, "data", db)
	if mErr := os.MkdirAll(dbDir, 0755); mErr != nil {
		return fmt.Errorf("creating %s: %w", dbDir, mErr)
	}

	// ---------------------------------- Reference -------------------------------- //
	seqs := filepath.Join(dbDir, "sequences.fa")
	if strings.HasSuffix(ref, ".gz") {
		seqs += ".gz"
	}
	fmt.Printf("Copying %s -> %s ...\n", ref, seqs)
	if cErr := copyForSnpEff(ref, seqs); cErr != nil {
		return cErr
	}

	// ---------------------------------- Annotation ------------------------------- //
	// snpEff reads GFF3 natively. Converting to GTF with gffread first drops the
	// gene records and the gene_name attribute, which makes snpEff invent one
	// synthetic gene per transcript named null.N and destroys gene-level
	// identity in every downstream report.
	var buildFmt, staged string
	switch {
	case strings.HasSuffix(gff, ".gff3.gz"), strings.HasSuffix(gff, ".gff.gz"):
		buildFmt, staged = "-gff3", "genes.gff.gz"
	case strings.HasSuffix(gff, ".gff3"), strings.HasSuffix(gff, ".gff"):
		buildFmt, staged = "-gff3", "genes.gff"
	case strings.HasSuffix(gff, ".gtf.gz"):
		buildFmt, staged = "-gtf22", "genes.gtf.gz"
	case strings.HasSuffix(gff, ".gtf"):
		buildFmt, staged = "-gtf22", "genes.gtf"
	default:
		return fmt.Errorf("unrecognised annotation format %q: expected .gff3, .gff, .gtf (optionally .gz)", gff)
	}
	staged = filepath.Join(dbDir, staged)

	// GFF3: point Parent= at snpEff's names and learn every name a transcript
	// goes by, so the CDS and protein records can be renamed to match.
	var aliases map[string]txAlias
	if buildFmt == "-gff3" {
		idx, iErr := readGffIndex(gff)
		if iErr != nil {
			return fmt.Errorf("reading transcript IDs from %s: %w", gff, iErr)
		}
		aliases = idx.txAliases
		fmt.Printf("Found %d transcripts in %s\n", idx.transcripts, gff)
		rewritten, sErr := stageGff(gff, staged, idx)
		if sErr != nil {
			return fmt.Errorf("staging %s: %w", gff, sErr)
		}
		if rewritten > 0 {
			fmt.Printf("Copied %s -> %s (Parent= rewritten to snpEff's gene_id/transcript_id names on %d lines)\n",
				gff, staged, rewritten)
		} else {
			fmt.Printf("Copied %s -> %s\n", gff, staged)
		}
	} else if cErr := copyForSnpEff(gff, staged); cErr != nil {
		return cErr
	} else {
		fmt.Printf("Copied %s -> %s\n", gff, staged)
	}
	fmt.Printf("Building with %s\n\n", buildFmt)

	// ------------------------- CDS and protein, ID-reconciled -------------------- //
	for _, f := range []struct{ src, name string }{{prot, "protein.fa"}, {cds, "cds.fa"}} {
		dst := filepath.Join(dbDir, f.name)
		if strings.HasSuffix(f.src, ".gz") {
			dst += ".gz"
		}
		renamed, sErr := stageFasta(f.src, dst, aliases)
		if sErr != nil {
			return fmt.Errorf("staging %s: %w", f.src, sErr)
		}
		if renamed > 0 {
			fmt.Printf("Copied %s -> %s (%d records renamed to their snpEff transcript name)\n", f.src, dst, renamed)
		} else {
			fmt.Printf("Copied %s -> %s\n", f.src, dst)
		}
	}

	// ----------------------------------- Build ----------------------------------- //
	cmdStr := fmt.Sprintf("snpEff build %s -v %s", buildFmt, db)
	fmt.Printf("\nRunning: %s\n\n", cmdStr)
	if bErr := utils.RunBashCmdVerbose(cmdStr); bErr != nil {
		return fmt.Errorf("snpEff build failed for %s: %w", db, bErr)
	}

	if !dbIsBuilt(snpEffDir, db) {
		return fmt.Errorf("snpEff build reported success but %s was not written",
			filepath.Join(dbDir, "snpEffectPredictor.bin"))
	}

	fmt.Printf("\nDatabase %s built successfully.\n", db)
	return nil
}

func CopyFile(src, dst string) error {
	sourceFile, sErr := os.Open(src)
	if sErr != nil {
		return fmt.Errorf("couldn't open source file %s: %w", src, sErr)
	}
	defer sourceFile.Close()

	dstFile, dErr := os.Create(dst)
	if dErr != nil {
		return fmt.Errorf("couldn't create destination file %s: %w", dst, dErr)
	}
	defer dstFile.Close()

	if _, err := io.Copy(dstFile, sourceFile); err != nil {
		return fmt.Errorf("failed to copy file contents: %w", err)
	}
	return dstFile.Close()
}

func CreateCustomDbFromConfig(configFile, species, version string) error {
	fmt.Println("Reading config file ...")
	cfg, err := utils.ReadConfig(configFile)
	if err != nil {
		return fmt.Errorf("reading config %s: %w", configFile, err)
	}
	fmt.Println("Reference:", cfg.Reference)
	fmt.Println("Proteins:", cfg.Proteins)
	fmt.Println("CDS:", cfg.CDS)
	fmt.Println("GFF:", cfg.GFF)

	for _, f := range []struct{ label, path string }{
		{"reference", cfg.Reference},
		{"protein", cfg.Proteins},
		{"CDS", cfg.CDS},
		{"GFF", cfg.GFF},
	} {
		if f.path == "" {
			return fmt.Errorf("config %s does not set a %s file", configFile, f.label)
		}
		if _, sErr := os.Stat(f.path); sErr != nil {
			return fmt.Errorf("%s file %s is not readable: %w", f.label, f.path, sErr)
		}
	}
	if species == "" {
		return fmt.Errorf("please provide a species name with --species")
	}
	if version == "" {
		return fmt.Errorf("please provide the reference version with --ref-version")
	}

	return CreateCustomDb(cfg.Reference, cfg.Proteins, cfg.CDS, species, cfg.GFF, version)
}
