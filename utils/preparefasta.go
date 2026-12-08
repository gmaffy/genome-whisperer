package utils

import (
	"bufio"
	"bytes"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
)

// Aligners are the short- and long-read aligners whose indexes PrepareFasta
// builds, in the order it builds them.
var Aligners = []string{"bwa-mem", "bwa-mem2", "bowtie2", "pbmm2"}

// Pbmm2IndexPreset is the preset PrepareFasta builds the pbmm2 index for.
// SUBREAD, CCS and HIFI share their minimizer settings (-k 19 -w 10), so this
// one index serves all three; alignment.EnsurePbmm2Index finds it under the
// same name and builds ISOSEQ/UNROLLED indexes on demand.
const Pbmm2IndexPreset = "HIFI"

// FaiSeq is one sequence of a reference as its .fai records it.
type FaiSeq struct {
	Name string
	Len  int64
}

// prepResult is one line of PrepareFasta's closing summary.
type prepResult struct{ what, status string }

// PrepareFasta makes a reference ready for every stage of genome-whisperer:
// the samtools .fai (+ .gzi when bgzipped), the GATK sequence dictionary, an
// index for every aligner whose indexer is installed, and the BLAST database.
//
// Each existing file is checked before it is trusted, not just stat'ed: an
// index that is missing a file, was cut short, or describes different
// sequences from the reference's .fai (other names, lengths or count) is
// rebuilt. A valid index is left alone, so re-running costs seconds. An aligner
// whose tool is not installed is reported and skipped rather than failing the
// run.
func PrepareFasta(ref string, threads int, verbose bool) error {
	return prepareFasta(ref, Aligners, false, threads, verbose)
}

// PrepareFastaFor is PrepareFasta restricted to the named aligners, for a
// caller that is about to align with one of them. Unlike PrepareFasta a
// missing indexer is an error, since the alignment that follows would fail. An
// empty list prepares the .fai, dictionary and BLAST database only.
func PrepareFastaFor(ref string, aligners []string, threads int, verbose bool) error {
	for _, a := range aligners {
		if !isAligner(a) {
			return fmt.Errorf("unsupported aligner: %s. Supported aligners are %s", a, strings.Join(Aligners, ", "))
		}
	}
	return prepareFasta(ref, aligners, true, threads, verbose)
}

// IndexesForAligner is the aligner list to hand PrepareFastaFor before
// aligning with aligner. pbmm2 is left out: its index depends on the preset,
// and the long-read alignment builds the one it needs itself.
func IndexesForAligner(aligner string) []string {
	if aligner == "pbmm2" {
		return nil
	}
	return []string{aligner}
}

func isAligner(a string) bool {
	for _, x := range Aligners {
		if x == a {
			return true
		}
	}
	return false
}

func prepareFasta(ref string, aligners []string, strict bool, threads int, verbose bool) error {
	if _, err := os.Stat(ref); err != nil {
		return fmt.Errorf("reference %s: %w", ref, err)
	}
	if threads < 1 {
		threads = 1
	}
	fmt.Printf("Preparing reference %s ...\n\n", ref)

	var results []prepResult
	var failed []string
	note := func(what, status string) { results = append(results, prepResult{what, status}) }

	// The .fai comes first: every other check compares against it.
	seqs, status, err := ensureFai(ref, verbose)
	if err != nil {
		return err
	}
	note("samtools faidx", status)

	status, err = ensureDict(ref, seqs, verbose)
	if err != nil {
		return err
	}
	note("GATK dictionary", status)

	for _, a := range aligners {
		status, err := ensureAlignerIndex(ref, a, seqs, threads, verbose)
		switch {
		case errors.Is(err, errToolMissing) && !strict:
			note(a, status)
		case err != nil:
			note(a, "FAILED: "+err.Error())
			failed = append(failed, a)
		default:
			note(a, status)
		}
	}

	status, err = ensureBlastDB(ref, seqs, verbose)
	if err != nil {
		note("BLAST database", "FAILED: "+err.Error())
		failed = append(failed, "BLAST database")
	} else {
		note("BLAST database", status)
	}

	fmt.Printf("\nReference preparation for %s:\n", ref)
	for _, r := range results {
		fmt.Printf("  %-16s %s\n", r.what, r.status)
	}
	fmt.Println()
	if len(failed) > 0 {
		return fmt.Errorf("preparing %s failed for: %s", ref, strings.Join(failed, ", "))
	}
	return nil
}

var errToolMissing = errors.New("tool not installed")

// ---------------------------------------------------------------- .fai --- //

// ReadFai parses a samtools .fai. It fails on any line that is not a valid
// index record, so a truncated or foreign file reads as corrupt.
func ReadFai(path string) ([]FaiSeq, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var seqs []FaiSeq
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<26)
	for n := 1; sc.Scan(); n++ {
		fields := strings.Split(sc.Text(), "\t")
		if len(fields) != 5 && len(fields) != 6 {
			return nil, fmt.Errorf("%s line %d: %d fields, expected 5", path, n, len(fields))
		}
		for _, num := range fields[1:] {
			if _, err := strconv.ParseInt(num, 10, 64); err != nil {
				return nil, fmt.Errorf("%s line %d: %q is not a number", path, n, num)
			}
		}
		l, _ := strconv.ParseInt(fields[1], 10, 64)
		seqs = append(seqs, FaiSeq{fields[0], l})
	}
	if err := sc.Err(); err != nil {
		return nil, err
	}
	if len(seqs) == 0 {
		return nil, fmt.Errorf("%s is empty", path)
	}
	return seqs, nil
}

func ensureFai(ref string, verbose bool) ([]FaiSeq, string, error) {
	fai := FaiPath(ref)
	reason := faiProblem(ref)
	if reason == "" {
		seqs, _ := ReadFai(fai)
		return seqs, "ok", nil
	}
	fmt.Printf("samtools index: %s; running samtools faidx %s ...\n", reason, ref)
	if err := RunExec(verbose, "samtools", "faidx", ref); err != nil {
		return nil, "", fmt.Errorf("samtools faidx %s failed: %v", ref, err)
	}
	seqs, err := ReadFai(fai)
	if err != nil {
		return nil, "", fmt.Errorf("samtools faidx wrote an unreadable index: %v", err)
	}
	return seqs, built(reason), nil
}

// faiProblem says why the .fai (and .gzi) cannot be used, or "" if they can.
func faiProblem(ref string) string {
	fai := FaiPath(ref)
	info, err := os.Stat(fai)
	if err != nil {
		return "missing"
	}
	if gzi := GziPath(ref); gzi != "" {
		if gi, err := os.Stat(gzi); err != nil || gi.Size() == 0 {
			return ".gzi missing"
		}
	}
	if _, err := ReadFai(fai); err != nil {
		return "corrupt (" + err.Error() + ")"
	}
	// htslib itself warns about this one, and re-indexing is cheap.
	if ri, err := os.Stat(ref); err == nil && ri.ModTime().After(info.ModTime()) {
		return "older than the reference"
	}
	return ""
}

// ----------------------------------------------------------- dictionary --- //

func ensureDict(ref string, seqs []FaiSeq, verbose bool) (string, error) {
	dictPath := DictPath(ref)
	reason := dictProblem(dictPath, seqs)
	if reason == "ok" {
		return "ok", nil
	}
	// A genome prepared before DictPath was corrected carries the dictionary
	// as genome.fa.gz.dict. If its contents are right only the name is wrong,
	// and copying beats re-reading a multi-gigabyte assembly.
	if legacy := LegacyDictPath(ref); legacy != "" && reason == "missing" && dictProblem(legacy, seqs) == "ok" {
		fmt.Printf("Adopting existing dictionary %s as %s (GATK derives the shorter name) ...\n", legacy, dictPath)
		if err := copyFile(legacy, dictPath); err != nil {
			return "", fmt.Errorf("copying %s to %s: %v", legacy, dictPath, err)
		}
		return "copied from " + filepath.Base(legacy), nil
	}

	// CreateSequenceDictionary refuses to overwrite, and a run cut short would
	// leave a half dictionary under the real name: build beside it, then rename.
	partial := filepath.Join(filepath.Dir(dictPath), fmt.Sprintf(".%s.partial.%d.dict", filepath.Base(dictPath), os.Getpid()))
	_ = os.Remove(partial)
	// htsjdk opens the reference together with any genome.dict beside it and
	// refuses to run when the two disagree, so a bad dictionary would block
	// its own replacement: move it aside for the build, back if the build fails.
	aside := ""
	if reason != "missing" {
		aside = fmt.Sprintf("%s.bad.%d", dictPath, os.Getpid())
		if err := os.Rename(dictPath, aside); err != nil {
			return "", fmt.Errorf("moving aside %s: %v", dictPath, err)
		}
	}
	fail := func(err error) (string, error) {
		_ = os.Remove(partial)
		if aside != "" {
			_ = os.Rename(aside, dictPath)
		}
		return "", err
	}
	fmt.Printf("GATK dictionary: %s; running gatk CreateSequenceDictionary -R %s ...\n", reason, ref)
	if err := RunExec(verbose, "gatk", "CreateSequenceDictionary", "-R", ref, "-O", partial); err != nil {
		return fail(fmt.Errorf("gatk CreateSequenceDictionary failed: %v", err))
	}
	if p := dictProblem(partial, seqs); p != "ok" {
		return fail(fmt.Errorf("gatk CreateSequenceDictionary wrote a dictionary that does not match the .fai: %s", p))
	}
	if err := os.Rename(partial, dictPath); err != nil {
		return fail(fmt.Errorf("installing %s: %v", dictPath, err))
	}
	if aside != "" {
		_ = os.Remove(aside)
	}
	return built(reason), nil
}

// dictProblem returns "ok", "missing", or why the dictionary does not describe
// the sequences in the .fai (same names, lengths and order).
func dictProblem(path string, seqs []FaiSeq) string {
	f, err := os.Open(path)
	if err != nil {
		return "missing"
	}
	defer f.Close()
	var got []FaiSeq
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<26)
	for sc.Scan() {
		line := sc.Text()
		if !strings.HasPrefix(line, "@SQ\t") {
			continue
		}
		var s FaiSeq
		for _, tag := range strings.Split(line, "\t")[1:] {
			switch {
			case strings.HasPrefix(tag, "SN:"):
				s.Name = tag[3:]
			case strings.HasPrefix(tag, "LN:"):
				s.Len, _ = strconv.ParseInt(tag[3:], 10, 64)
			}
		}
		got = append(got, s)
	}
	if err := sc.Err(); err != nil {
		return "corrupt (" + err.Error() + ")"
	}
	if p := compareSeqs(got, seqs, false); p != "" {
		return "does not match the reference (" + p + ")"
	}
	return "ok"
}

// compareSeqs checks an index's sequence list against the .fai. With subset,
// the index may leave sequences out (bowtie2 drops empty and all-N ones), but
// what it lists must be in the .fai, in order, with the same lengths.
func compareSeqs(got, want []FaiSeq, subset bool) string {
	if !subset && len(got) != len(want) {
		return fmt.Sprintf("%d sequences, the .fai has %d", len(got), len(want))
	}
	j := 0
	for _, g := range got {
		for j < len(want) && subset && want[j].Name != g.Name {
			j++
		}
		if j >= len(want) {
			return fmt.Sprintf("sequence %s is not in the .fai", g.Name)
		}
		if want[j].Name != g.Name {
			return fmt.Sprintf("sequence %s where the .fai has %s", g.Name, want[j].Name)
		}
		if want[j].Len != g.Len {
			return fmt.Sprintf("%s is %d bp, the .fai says %d", g.Name, g.Len, want[j].Len)
		}
		j++
	}
	if len(got) == 0 {
		return "no sequences"
	}
	return ""
}

// ------------------------------------------------------- aligner indexes --- //

// alignerIndex describes how one aligner's index is laid out, checked and built.
type alignerIndex struct {
	tool string
	// fileSets are the complete sets of extensions the index may consist of;
	// any one set fully present counts (bowtie2 writes .bt2 or, for large
	// genomes, .bt2l).
	fileSets [][]string
	check    func(prefix string, seqs []FaiSeq) string
	build    func(ref, prefix string, threads int) (string, []string)
}

func alignerIndexes(name string) alignerIndex {
	switch name {
	case "bwa-mem":
		return alignerIndex{
			tool:     "bwa",
			fileSets: [][]string{{".amb", ".ann", ".bwt", ".pac", ".sa"}},
			check:    checkBwaFamily,
			build: func(ref, prefix string, _ int) (string, []string) {
				return "bwa", []string{"index", "-p", prefix, ref}
			},
		}
	case "bwa-mem2":
		return alignerIndex{
			tool:     "bwa-mem2",
			fileSets: [][]string{{".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac"}},
			check: func(prefix string, seqs []FaiSeq) string {
				if p := checkBwaFamily(prefix, seqs); p != "" {
					return p
				}
				// .0123 holds the forward and reverse strands, one byte a base.
				return checkSize(prefix+".0123", 2*totalLen(seqs))
			},
			build: func(ref, prefix string, _ int) (string, []string) {
				return "bwa-mem2", []string{"index", "-p", prefix, ref}
			},
		}
	case "bowtie2":
		bt := []string{".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"}
		var btl []string
		for _, e := range bt {
			btl = append(btl, e+"l")
		}
		return alignerIndex{
			tool:     "bowtie2-build",
			fileSets: [][]string{bt, btl},
			check:    checkBowtie2,
			build: func(ref, prefix string, threads int) (string, []string) {
				return "bowtie2-build", []string{"--threads", strconv.Itoa(threads), ref, prefix}
			},
		}
	case "pbmm2":
		return alignerIndex{
			tool:     "pbmm2",
			fileSets: [][]string{{"." + Pbmm2IndexPreset + ".mmi"}},
			check: func(prefix string, seqs []FaiSeq) string {
				return checkMmi(prefix+"."+Pbmm2IndexPreset+".mmi", seqs)
			},
			build: func(ref, prefix string, threads int) (string, []string) {
				return "pbmm2", []string{"index", "--preset", Pbmm2IndexPreset, "-j", strconv.Itoa(threads), ref, prefix + "." + Pbmm2IndexPreset + ".mmi"}
			},
		}
	}
	panic("unknown aligner " + name)
}

// AlignerIndexProblem says why ref's index for aligner cannot be used, or ""
// when it is complete and matches the reference's .fai.
func AlignerIndexProblem(ref, aligner string) string {
	seqs, err := ReadFai(FaiPath(ref))
	if err != nil {
		return "reference .fai unreadable: " + err.Error()
	}
	return indexProblem(ref, alignerIndexes(aligner), seqs)
}

func indexProblem(prefix string, ix alignerIndex, seqs []FaiSeq) string {
	set := presentSet(prefix, ix.fileSets)
	if set == nil {
		var missing []string
		for _, ext := range ix.fileSets[0] {
			if fi, err := os.Stat(prefix + ext); err != nil || fi.Size() == 0 {
				missing = append(missing, ext)
			}
		}
		// .amb, .ann and .pac are shared with the other bwa, so finding only
		// those means this aligner's own index was never built.
		own := 0
		for _, ext := range ix.fileSets[0] {
			if ext != ".amb" && ext != ".ann" && ext != ".pac" {
				own++
			}
		}
		ownMissing := 0
		for _, ext := range missing {
			if ext != ".amb" && ext != ".ann" && ext != ".pac" {
				ownMissing++
			}
		}
		if len(missing) == len(ix.fileSets[0]) || (ownMissing == own && own > 0) {
			return "missing"
		}
		return "incomplete (no " + strings.Join(missing, ", ") + ")"
	}
	if p := ix.check(prefix, seqs); p != "" {
		return "corrupt (" + p + ")"
	}
	return ""
}

// presentSet returns the first file set whose files all exist and are
// non-empty, or nil.
func presentSet(prefix string, sets [][]string) []string {
	for _, set := range sets {
		ok := true
		for _, ext := range set {
			if fi, err := os.Stat(prefix + ext); err != nil || fi.Size() == 0 {
				ok = false
				break
			}
		}
		if ok {
			return set
		}
	}
	return nil
}

func ensureAlignerIndex(ref, aligner string, seqs []FaiSeq, threads int, verbose bool) (string, error) {
	ix := alignerIndexes(aligner)
	if aligner == "pbmm2" && IsBgzippedFasta(ref) {
		// pbmm2 aligns straight from the FASTA in this case; see
		// alignment.EnsurePbmm2Index.
		return "skipped (pbmm2 indexes uncompressed references only)", nil
	}
	reason := indexProblem(ref, ix, seqs)
	if reason == "" {
		return "ok", nil
	}
	if aligner == "pbmm2" && reason == "missing" && checkMmi(ref+".mmi", seqs) == "" {
		// Built before index names carried the preset; still used by AlignReads.
		return "ok (" + filepath.Base(ref) + ".mmi)", nil
	}
	if _, err := exec.LookPath(ix.tool); err != nil {
		return "skipped (" + ix.tool + " not installed)", fmt.Errorf("%w: %s is needed to index for %s", errToolMissing, ix.tool, aligner)
	}

	// Built under a process-unique prefix and renamed into place, so a run cut
	// short never leaves a half index under the real name, and two runs
	// sharing a genomes directory don't write into each other's files.
	partial := fmt.Sprintf("%s.partial.%d", ref, os.Getpid())
	cleanup := func() {
		matches, _ := filepath.Glob(globEscape(partial) + ".*")
		for _, m := range matches {
			_ = os.Remove(m)
		}
	}
	cleanup()
	prog, args := ix.build(ref, partial, threads)
	fmt.Printf("%s index %s; running %s %s ...\n", aligner, reason, prog, strings.Join(args, " "))
	if err := RunExec(verbose, prog, args...); err != nil {
		cleanup()
		return "", fmt.Errorf("%s indexing failed: %v", aligner, err)
	}
	set := presentSet(partial, ix.fileSets)
	if set == nil {
		cleanup()
		return "", fmt.Errorf("%s finished but did not write a complete index", prog)
	}
	if p := ix.check(partial, seqs); p != "" {
		cleanup()
		return "", fmt.Errorf("%s wrote an index that fails its check: %s", prog, p)
	}
	for _, ext := range set {
		if err := os.Rename(partial+ext, ref+ext); err != nil {
			cleanup()
			return "", fmt.Errorf("installing %s: %v", ref+ext, err)
		}
	}
	cleanup()
	return built(reason), nil
}

// checkBwaFamily checks the .ann/.amb/.pac that bwa and bwa-mem2 share (the
// files are byte-identical between the two).
func checkBwaFamily(prefix string, seqs []FaiSeq) string {
	total := totalLen(seqs)
	got, lpac, err := readBwaAnn(prefix + ".ann")
	if err != nil {
		return err.Error()
	}
	if lpac != total {
		return fmt.Sprintf(".ann covers %d bp, the reference has %d", lpac, total)
	}
	if p := compareSeqs(got, seqs, false); p != "" {
		return ".ann: " + p
	}
	if p := checkBwaAmb(prefix+".amb", total, len(seqs)); p != "" {
		return p
	}
	// bwa packs four bases a byte and ends the file with two trailer bytes.
	return checkSize(prefix+".pac", total/4+2)
}

// readBwaAnn parses a bwa .ann: a "l_pac n_seqs seed" header, then two lines
// per sequence: "gi name [comment]" and "offset length n_ambs".
func readBwaAnn(path string) ([]FaiSeq, int64, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, 0, err
	}
	defer f.Close()
	sc := bufio.NewScanner(f)
	sc.Buffer(make([]byte, 1<<20), 1<<26)
	bad := func(what string) ([]FaiSeq, int64, error) {
		return nil, 0, fmt.Errorf("%s: %s", filepath.Base(path), what)
	}
	if !sc.Scan() {
		return bad("empty")
	}
	var lpac, n int64
	if _, err := fmt.Sscan(sc.Text(), &lpac, &n); err != nil {
		return bad("unreadable header")
	}
	seqs := make([]FaiSeq, 0, n)
	for i := int64(0); i < n; i++ {
		if !sc.Scan() {
			return bad(fmt.Sprintf("ends after %d of %d sequences", i, n))
		}
		name := strings.Fields(sc.Text())
		if !sc.Scan() || len(name) < 2 {
			return bad(fmt.Sprintf("ends after %d of %d sequences", i, n))
		}
		var off, l int64
		if _, err := fmt.Sscan(sc.Text(), &off, &l); err != nil {
			return bad(fmt.Sprintf("unreadable record for %s", name[1]))
		}
		seqs = append(seqs, FaiSeq{name[1], l})
	}
	return seqs, lpac, sc.Err()
}

func checkBwaAmb(path string, total int64, n int) string {
	f, err := os.Open(path)
	if err != nil {
		return err.Error()
	}
	defer f.Close()
	var lpac, nSeqs, holes int64
	if _, err := fmt.Fscan(f, &lpac, &nSeqs, &holes); err != nil {
		return ".amb: unreadable header"
	}
	if lpac != total || nSeqs != int64(n) {
		return fmt.Sprintf(".amb describes %d sequences / %d bp, the reference has %d / %d", nSeqs, lpac, n, total)
	}
	return ""
}

func checkBowtie2(prefix string, seqs []FaiSeq) string {
	set := presentSet(prefix, alignerIndexes("bowtie2").fileSets)
	// Every bowtie2 index file but .4 (the packed sequence) opens with the
	// int32 1, its endianness check.
	for _, ext := range set {
		if strings.HasPrefix(ext, ".4.") {
			continue
		}
		var one int32
		if err := readLE(prefix+ext, &one); err != nil || one != 1 {
			return ext + ": not a bowtie2 index file"
		}
	}
	if _, err := exec.LookPath("bowtie2-inspect"); err != nil {
		return "" // headers look right; names can't be listed without bowtie2-inspect
	}
	out, err := exec.Command("bowtie2-inspect", "-s", prefix).Output()
	if err != nil {
		return "bowtie2-inspect cannot read it"
	}
	var got []FaiSeq
	for _, line := range strings.Split(string(out), "\n") {
		if !strings.HasPrefix(line, "Sequence-") {
			continue
		}
		f := strings.Split(line, "\t")
		if len(f) < 3 {
			return "bowtie2-inspect: unexpected line " + line
		}
		l, err := strconv.ParseInt(f[len(f)-1], 10, 64)
		if err != nil {
			return "bowtie2-inspect: unexpected line " + line
		}
		name := strings.Fields(f[1])
		if len(name) == 0 {
			return "bowtie2-inspect: unnamed sequence"
		}
		got = append(got, FaiSeq{name[0], l})
	}
	if p := compareSeqs(got, seqs, true); p != "" {
		return p
	}
	return ""
}

// checkMmi reads a minimap2/pbmm2 .mmi header: "MMI\2", five uint32 (w, k, b,
// n_seq, flag), then per sequence a uint8 name length, the name and a uint32
// length. A genome too big for one index part is split into several; the
// first part's sequences must then lead the .fai.
func checkMmi(path string, seqs []FaiSeq) string {
	f, err := os.Open(path)
	if err != nil {
		return "missing"
	}
	defer f.Close()
	r := bufio.NewReader(f)
	magic := make([]byte, 4)
	if _, err := io.ReadFull(r, magic); err != nil || !bytes.Equal(magic, []byte("MMI\x02")) {
		return filepath.Base(path) + ": not a minimap2 index"
	}
	var hdr [5]uint32
	if err := binary.Read(r, binary.LittleEndian, &hdr); err != nil {
		return filepath.Base(path) + ": truncated header"
	}
	n := int(hdr[3])
	if n == 0 || n > len(seqs) {
		return fmt.Sprintf("%s: %d sequences, the .fai has %d", filepath.Base(path), n, len(seqs))
	}
	got := make([]FaiSeq, 0, n)
	for i := 0; i < n; i++ {
		l, err := r.ReadByte()
		if err != nil {
			return filepath.Base(path) + ": truncated sequence list"
		}
		name := make([]byte, l)
		var slen uint32
		if _, err := io.ReadFull(r, name); err != nil || binary.Read(r, binary.LittleEndian, &slen) != nil {
			return filepath.Base(path) + ": truncated sequence list"
		}
		got = append(got, FaiSeq{string(name), int64(slen)})
	}
	if p := compareSeqs(got, seqs[:n], false); p != "" {
		return filepath.Base(path) + ": " + p
	}
	return ""
}

func readLE(path string, v any) error {
	f, err := os.Open(path)
	if err != nil {
		return err
	}
	defer f.Close()
	return binary.Read(f, binary.LittleEndian, v)
}

func checkSize(path string, want int64) string {
	fi, err := os.Stat(path)
	if err != nil {
		return filepath.Base(path) + " missing"
	}
	if fi.Size() != want {
		return fmt.Sprintf("%s is %d bytes, expected %d", filepath.Base(path), fi.Size(), want)
	}
	return ""
}

func totalLen(seqs []FaiSeq) int64 {
	var t int64
	for _, s := range seqs {
		t += s.Len
	}
	return t
}

func built(reason string) string {
	if reason == "missing" {
		return "built"
	}
	return "rebuilt: " + reason
}

func globEscape(s string) string {
	r := strings.NewReplacer(`*`, `\*`, `?`, `\?`, `[`, `\[`, `\`, `\\`)
	return r.Replace(s)
}

// ---------------------------------------------------------------- BLAST --- //

func ensureBlastDB(ref string, seqs []FaiSeq, verbose bool) (string, error) {
	reason := "missing"
	if HasBlastDB(ref) {
		reason = blastDBProblem(ref, seqs)
		if reason == "" {
			return "ok", nil
		}
	}
	// makeblastdb opens plain text only, so a bgzipped reference is
	// decompressed into its stdin and the database still lands under the
	// reference's own full name (genome.fa.gz.nsq beside genome.fa.gz). -title
	// is required for stdin input, and pipefail because makeblastdb exits 0 on
	// truncated input.
	mbdbStr := fmt.Sprintf(`makeblastdb -in %s -dbtype nucl -out %s`, ref, ref)
	if IsBgzippedFasta(ref) {
		mbdbStr = fmt.Sprintf(`set -o pipefail; gzip -cd %s | makeblastdb -in - -dbtype nucl -title %s -out %s`,
			ref, filepath.Base(ref), ref)
	}
	fmt.Printf("BLAST database: %s; running %s ...\n", reason, mbdbStr)
	var err error
	if verbose {
		err = RunBashCmdVerbose(mbdbStr)
	} else {
		err = RunBashCmd(mbdbStr)
	}
	if err != nil {
		return "", fmt.Errorf("makeblastdb failed: %v", err)
	}
	return built(reason), nil
}

var blastInfoRe = regexp.MustCompile(`([\d,]+) sequences; ([\d,]+) total bases`)

// blastDBProblem compares the database's sequence and base counts with the
// .fai. Without blastdbcmd the database is trusted as found.
func blastDBProblem(ref string, seqs []FaiSeq) string {
	if _, err := exec.LookPath("blastdbcmd"); err != nil {
		return ""
	}
	out, err := exec.Command("blastdbcmd", "-db", ref, "-info").Output()
	if err != nil {
		return "corrupt (blastdbcmd cannot read it)"
	}
	m := blastInfoRe.FindSubmatch(out)
	if m == nil {
		return "corrupt (blastdbcmd -info gives no counts)"
	}
	n, _ := strconv.ParseInt(strings.ReplaceAll(string(m[1]), ",", ""), 10, 64)
	bases, _ := strconv.ParseInt(strings.ReplaceAll(string(m[2]), ",", ""), 10, 64)
	if n != int64(len(seqs)) || bases != totalLen(seqs) {
		return fmt.Sprintf("does not match the reference (%d sequences / %d bp, the .fai has %d / %d)", n, bases, len(seqs), totalLen(seqs))
	}
	return ""
}
