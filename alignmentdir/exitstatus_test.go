package alignmentdir

import (
	"os"
	"path/filepath"
	"testing"
)

// RunAlignReadsDir reports failure as an error so AlignReads can exit non-zero;
// a run with nothing to do is not a failure.
func TestRunAlignReadsDirReportsFailure(t *testing.T) {
	run := func(dataDir, species, refVer, ref string) error {
		return RunAlignReadsDir(dataDir, species, refVer, ref, "", false, "ERROR", "bwa-mem", "HIFI", true, true, false, false, nil, 1, nil)
	}

	tmp := t.TempDir()
	ref := filepath.Join(tmp, "ref.fa")
	if err := os.WriteFile(ref, []byte(">c1\nACGT\n"), 0o644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(filepath.Join(tmp, "ref.dict"), []byte("@HD\tVN:1.6\n@SQ\tSN:c1\tLN:4\n"), 0o644); err != nil {
		t.Fatal(err)
	}

	if err := run(filepath.Join(tmp, "missing"), "sp", "v1", ref); err == nil {
		t.Error("missing data directory: want an error, got nil")
	}
	if err := run(tmp, "", "v1", ref); err == nil {
		t.Error("no species: want an error, got nil")
	}
	if err := run(tmp, "sp", "v1", filepath.Join(tmp, "nope.fa")); err == nil {
		t.Error("missing reference: want an error, got nil")
	}
	if err := run(tmp, "sp", "v1", ref); err != nil {
		t.Errorf("no samples under the species: want nil (nothing to do), got %v", err)
	}
}
