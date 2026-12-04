package utils

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestLimitedBufferCapsRetainedBytes(t *testing.T) {
	lb := &limitedBuffer{max: 1024}
	chunk := bytes.Repeat([]byte("A"), 4096)

	for range 10 {
		n, err := lb.Write(chunk)
		if err != nil {
			t.Fatalf("unexpected write error: %v", err)
		}
		if n != len(chunk) {
			t.Fatalf("Write returned %d, want %d", n, len(chunk))
		}
	}
	if got := len(lb.String()); got != 1024 {
		t.Fatalf("retained %d bytes, want 1024", got)
	}
}

func TestValidateBamQuickAndDeepModes(t *testing.T) {
	tmp := t.TempDir()
	binDir := filepath.Join(tmp, "bin")
	if err := os.MkdirAll(binDir, 0755); err != nil {
		t.Fatal(err)
	}
	logFile := filepath.Join(tmp, "samtools.log")
	samtoolsScript := filepath.Join(binDir, "samtools")
	script := "#!/usr/bin/env bash\n" +
		"echo \"$*\" >> " + logFile + "\n" +
		"if [[ \"$1\" == \"quickcheck\" && \"$*\" == *\"bad_eof\"* ]]; then\n" +
		"  echo \"missing EOF block\" >&2\n" +
		"  exit 1\n" +
		"fi\n" +
		"if [[ \"$1\" == \"view\" ]]; then\n" +
		"  echo \"123456\"\n" +
		"fi\n" +
		"exit 0\n"
	if err := os.WriteFile(samtoolsScript, []byte(script), 0755); err != nil {
		t.Fatal(err)
	}
	t.Setenv("PATH", binDir+string(os.PathListSeparator)+os.Getenv("PATH"))

	bam := filepath.Join(tmp, "sample.cram")
	ref := filepath.Join(tmp, "ref.fa")

	if err := ValidateBam(bam, ref, false, true); err != nil {
		t.Fatalf("quick ValidateBam failed: %v", err)
	}
	if err := ValidateBam(bam, ref, false, false); err != nil {
		t.Fatalf("deep ValidateBam failed: %v", err)
	}

	raw, err := os.ReadFile(logFile)
	if err != nil {
		t.Fatal(err)
	}
	lines := strings.Split(strings.TrimSpace(string(raw)), "\n")
	if len(lines) != 3 {
		t.Fatalf("got %d samtools calls, want 3:\n%s", len(lines), string(raw))
	}
	if lines[0] != "quickcheck "+bam {
		t.Errorf("call 0 = %q", lines[0])
	}
	if lines[1] != "quickcheck "+bam {
		t.Errorf("call 1 = %q", lines[1])
	}
	if lines[2] != "view -T "+ref+" -c "+bam {
		t.Errorf("call 2 = %q, want 'view -T %s -c %s'", lines[2], ref, bam)
	}

	badBam := filepath.Join(tmp, "bad_eof.cram")
	if err := ValidateBam(badBam, ref, false, false); err == nil || !strings.Contains(err.Error(), "missing EOF block") {
		t.Fatalf("expected missing EOF failure in deep ValidateBam, got: %v", err)
	}
}

func TestValidateGvcfCsiAndReadOnlyFriendly(t *testing.T) {
	tmp := t.TempDir()
	binDir := filepath.Join(tmp, "bin")
	if err := os.MkdirAll(binDir, 0755); err != nil {
		t.Fatal(err)
	}
	logFile := filepath.Join(tmp, "bcftools.log")
	bcftoolsScript := filepath.Join(binDir, "bcftools")
	script := "#!/usr/bin/env bash\n" +
		"echo \"$*\" >> " + logFile + "\n" +
		"if [[ \"$1\" == \"index\" && \"$2\" == \"--tbi\" ]]; then\n" +
		"  echo \"tbx_index_build failed: region exceeds 2^29\" >&2\n" +
		"  exit 1\n" +
		"fi\n" +
		"if [[ \"$1\" == \"index\" && \"$2\" == \"--csi\" ]]; then\n" +
		"  touch \"$3.csi\"\n" +
		"  exit 0\n" +
		"fi\n" +
		"exit 0\n"
	if err := os.WriteFile(bcftoolsScript, []byte(script), 0755); err != nil {
		t.Fatal(err)
	}
	t.Setenv("PATH", binDir+string(os.PathListSeparator)+os.Getenv("PATH"))

	// 1. Existing .csi on a >536.8 Mb chromosome must pass deep validation without
	// calling --tbi or rewriting the .csi file.
	csiVcf := filepath.Join(tmp, "giant.vcf.gz")
	if err := os.WriteFile(csiVcf, []byte("bgzf"), 0644); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(csiVcf+".csi", []byte("csi-bytes"), 0444); err != nil {
		t.Fatal(err)
	}
	if err := ValidateGvcf(csiVcf, false, false); err != nil {
		t.Fatalf("expected existing .csi VCF to pass deep ValidateGvcf, got: %v", err)
	}

	// 2. Unindexed giant-chromosome .vcf.gz falls back from --tbi to --csi.
	unindexed := filepath.Join(tmp, "unindexed_giant.vcf.gz")
	if err := os.WriteFile(unindexed, []byte("bgzf"), 0644); err != nil {
		t.Fatal(err)
	}
	if err := ValidateGvcf(unindexed, false, false); err != nil {
		t.Fatalf("expected unindexed giant VCF to fall back to --csi, got: %v", err)
	}
	if _, err := os.Stat(unindexed + ".csi"); err != nil {
		t.Errorf("expected fallback .csi index to be created: %v", err)
	}
}
