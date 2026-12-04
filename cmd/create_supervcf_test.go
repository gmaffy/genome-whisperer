package cmd

import (
	"slices"
	"testing"
)

func TestCreateSuperVcfDeps(t *testing.T) {
	t.Run("deepvariant requires gatk for VariantsToTable", func(t *testing.T) {
		deps, err := createSuperVcfDeps("deepvariant", "glnexus")
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		for _, want := range []string{"bcftools", "tabix", "snpEff", "java", "gatk", "docker", "glnexus_cli", "bgzip"} {
			if !slices.Contains(deps, want) {
				t.Errorf("deps %v missing %q", deps, want)
			}
		}
	})

	t.Run("gatk with gatk merger", func(t *testing.T) {
		deps, err := createSuperVcfDeps("gatk", "gatk")
		if err != nil {
			t.Fatalf("unexpected error: %v", err)
		}
		for _, want := range []string{"bcftools", "tabix", "snpEff", "java", "gatk"} {
			if !slices.Contains(deps, want) {
				t.Errorf("deps %v missing %q", deps, want)
			}
		}
		if slices.Contains(deps, "docker") || slices.Contains(deps, "glnexus_cli") {
			t.Errorf("unexpected extra deps for gatk/gatk: %v", deps)
		}
	})

	t.Run("deepvariant rejects non-glnexus merger", func(t *testing.T) {
		if _, err := createSuperVcfDeps("deepvariant", "gatk"); err == nil {
			t.Fatal("expected error when deepvariant uses gatk merger")
		}
	})

	t.Run("invalid caller rejected", func(t *testing.T) {
		if _, err := createSuperVcfDeps("bogus", "gatk"); err == nil {
			t.Fatal("expected error for unknown caller")
		}
	})
}
