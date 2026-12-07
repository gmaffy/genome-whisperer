package utils

import (
	"errors"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"
)

func TestParseGPUMode(t *testing.T) {
	for in, want := range map[string]GPUMode{"": GPUOff, "off": GPUOff, "AUTO": GPUAuto, " on ": GPUOn} {
		got, err := ParseGPUMode(in)
		if err != nil || got != want {
			t.Errorf("ParseGPUMode(%q) = %q, %v; want %q", in, got, err, want)
		}
	}
	if _, err := ParseGPUMode("yes"); err == nil {
		t.Error("ParseGPUMode(yes) should fail")
	}
}

const smiTwoA100 = `0, NVIDIA A100-SXM4-80GB, 81920, 8.0, 570.86.15, Disabled
1, NVIDIA A100-SXM4-80GB, 81920, 8.0, 570.86.15, Disabled
`

func TestParseNvidiaSmi(t *testing.T) {
	gpus, err := ParseNvidiaSmi(smiTwoA100)
	if err != nil {
		t.Fatal(err)
	}
	if len(gpus) != 2 {
		t.Fatalf("got %d GPUs, want 2", len(gpus))
	}
	g := gpus[1]
	if g.Index != 1 || g.MemoryMiB != 81920 || g.ComputeCap != 8.0 || g.DriverMajor != 570 || g.MIG {
		t.Errorf("unexpected parse: %+v", g)
	}
	// Older drivers print [N/A] for MIG on cards without it.
	gpus, err = ParseNvidiaSmi("0, Tesla T4, 15360, 7.5, 535.104.05, [N/A]\n")
	if err != nil || len(gpus) != 1 || gpus[0].MIG {
		t.Errorf("T4 parse: %+v, %v", gpus, err)
	}
	if _, err := ParseNvidiaSmi("garbage"); err == nil {
		t.Error("expected an error for malformed output")
	}
}

func TestQualifyGPUs(t *testing.T) {
	gpus := []GPUInfo{
		{Index: 0, Name: "A100", MemoryMiB: 81920, ComputeCap: 8.0, DriverMajor: 570},
		{Index: 1, Name: "T4", MemoryMiB: 15360, ComputeCap: 7.5, DriverMajor: 570},   // 15 GB: too small
		{Index: 2, Name: "P100", MemoryMiB: 16384, ComputeCap: 6.0, DriverMajor: 570}, // too old
		{Index: 3, Name: "A100", MemoryMiB: 40960, ComputeCap: 8.0, DriverMajor: 470}, // old driver
		{Index: 4, Name: "A100", MemoryMiB: 40960, ComputeCap: 8.0, DriverMajor: 570, MIG: true},
		{Index: 5, Name: "A4000", MemoryMiB: 16376 + 8, ComputeCap: 8.6, DriverMajor: 610}, // exactly 16 GB
	}
	usable, rejected := QualifyGPUs(gpus)
	var ids []int
	for _, g := range usable {
		ids = append(ids, g.Index)
	}
	if !slices.Equal(ids, []int{0, 5}) {
		t.Errorf("usable = %v, want [0 5]", ids)
	}
	if len(rejected) != 4 {
		t.Errorf("rejected %d, want 4: %v", len(rejected), rejected)
	}
}

// fakeSystem points the probe at canned answers and restores the real ones.
func fakeSystem(t *testing.T, missing string, smi string, containerErr error, hostGB int) {
	t.Helper()
	oldLook, oldOut, oldMem := pbLookPath, pbCmdOutput, pbHostMemGiB
	t.Cleanup(func() { pbLookPath, pbCmdOutput, pbHostMemGiB = oldLook, oldOut, oldMem })
	pbLookPath = func(name string) (string, error) {
		if name == missing {
			return "", errors.New("not found")
		}
		return "/usr/bin/" + name, nil
	}
	pbCmdOutput = func(name string, args ...string) ([]byte, error) {
		if name == "nvidia-smi" {
			return []byte(smi), nil
		}
		return []byte("pbrun 4.8.0"), containerErr
	}
	pbHostMemGiB = func() int { return hostGB }
}

func TestResolveParabricksOffTouchesNothing(t *testing.T) {
	fakeSystem(t, "", "", nil, 256)
	pbCmdOutput = func(string, ...string) ([]byte, error) { t.Fatal("ran a command with --gpu off"); return nil, nil }
	pb, err := ResolveParabricks(ParabricksConfig{Mode: GPUOff})
	if err != nil || pb.Active() {
		t.Fatalf("off: active=%v err=%v", pb.Active(), err)
	}
}

func TestResolveParabricksAutoAndOn(t *testing.T) {
	fakeSystem(t, "", smiTwoA100, nil, 256)
	pb, err := ResolveParabricks(ParabricksConfig{Mode: GPUAuto})
	if err != nil || !pb.Active() {
		t.Fatalf("auto on a qualifying machine: active=%v err=%v", pb.Active(), err)
	}
	if pb.MustUseGPU() || pb.Concurrency() != 2 || pb.LowMemory {
		t.Errorf("auto: required=%v concurrency=%d lowmem=%v", pb.MustUseGPU(), pb.Concurrency(), pb.LowMemory)
	}
	if pb.Image != ParabricksImageRepo+":"+DefaultParabricksVersion {
		t.Errorf("image = %s", pb.Image)
	}

	pb, err = ResolveParabricks(ParabricksConfig{Mode: GPUOn, GPUsPerJob: 2, Version: "4.7.0-1"})
	if err != nil || !pb.MustUseGPU() || pb.Concurrency() != 1 || !strings.HasSuffix(pb.Image, ":4.7.0-1") {
		t.Errorf("on with 2 per job: %+v err=%v", pb, err)
	}
}

func TestResolveParabricksFallsBackOrFails(t *testing.T) {
	cases := map[string]func(t *testing.T){
		"no docker":       func(t *testing.T) { fakeSystem(t, "docker", smiTwoA100, nil, 256) },
		"small GPU":       func(t *testing.T) { fakeSystem(t, "", "0, T4, 15360, 7.5, 570.1, Disabled\n", nil, 256) },
		"container fails": func(t *testing.T) { fakeSystem(t, "", smiTwoA100, errors.New("could not select device driver"), 256) },
		"too few for job": func(t *testing.T) { fakeSystem(t, "", "0, A100, 81920, 8.0, 570.1, Disabled\n", nil, 256) },
	}
	for name, setup := range cases {
		t.Run(name, func(t *testing.T) {
			setup(t)
			perJob := 1
			if name == "too few for job" {
				perJob = 2
			}
			pb, err := ResolveParabricks(ParabricksConfig{Mode: GPUAuto, GPUsPerJob: perJob})
			if err != nil || pb.Active() || pb.Reason == "" {
				t.Errorf("auto should fall back with a reason: active=%v reason=%q err=%v", pb.Active(), pb.Reason, err)
			}
			if _, err := ResolveParabricks(ParabricksConfig{Mode: GPUOn, GPUsPerJob: perJob}); err == nil {
				t.Error("on should fail")
			}
		})
	}
}

func TestLowMemoryForSixteenGBCards(t *testing.T) {
	fakeSystem(t, "", "0, RTX A4000, 16384, 8.6, 570.1, Disabled\n1, RTX A4000, 16384, 8.6, 570.1, Disabled\n", nil, 256)
	pb, err := ResolveParabricks(ParabricksConfig{Mode: GPUAuto})
	if err != nil || !pb.Active() || !pb.LowMemory {
		t.Errorf("16 GB cards should enable low-memory: %+v err=%v", pb, err)
	}
}

func TestNilParabricksIsDisabled(t *testing.T) {
	var pb *Parabricks
	if pb.Active() || pb.MustUseGPU() || pb.Concurrency() != 0 || pb.Summary() != "GPU: off" {
		t.Error("a nil backend must behave as disabled")
	}
}

func TestSlotsGroupDevices(t *testing.T) {
	pb := &Parabricks{Enabled: true, GPUsPerJob: 2, GPUs: []GPUInfo{{Index: 0}, {Index: 1}, {Index: 2}, {Index: 3}, {Index: 4}}}
	pb.initSlots()
	got := []string{<-pb.slots, <-pb.slots}
	if !slices.Equal(got, []string{"0,1", "2,3"}) || pb.Concurrency() != 2 {
		t.Errorf("slots = %v (cap %d), want [0,1 2,3] with GPU 4 unused", got, pb.Concurrency())
	}
}

func TestDockerArgs(t *testing.T) {
	args := DockerArgs("img:1", "0,1", "1000:1000", "/scratch", []string{"/data", "/ref"},
		"haplotypecaller", "--ref", "/ref/r.fa")
	joined := strings.Join(args, " ")
	for _, want := range []string{
		`run --rm --gpus "device=0,1"`,
		"--user 1000:1000",
		"-v /data:/data -v /ref:/ref",
		"--workdir /scratch",
		"img:1 pbrun haplotypecaller --ref /ref/r.fa",
	} {
		if !strings.Contains(joined, want) {
			t.Errorf("docker args missing %q:\n%s", want, joined)
		}
	}
}

func TestMountDirsFollowsSymlinks(t *testing.T) {
	root := t.TempDir()
	realDir := filepath.Join(root, "real")
	linkDir := filepath.Join(root, "links")
	for _, d := range []string{realDir, linkDir} {
		if err := os.MkdirAll(d, 0o755); err != nil {
			t.Fatal(err)
		}
	}
	target := filepath.Join(realDir, "s1.cram")
	if err := os.WriteFile(target, nil, 0o644); err != nil {
		t.Fatal(err)
	}
	link := filepath.Join(linkDir, "s1.cram")
	if err := os.Symlink(target, link); err != nil {
		t.Fatal(err)
	}
	realRoot, _ := filepath.EvalSymlinks(root)
	got := MountDirs(link, filepath.Join(linkDir, "other.fa"), "")
	wantReal := filepath.Join(realRoot, "real")
	if !slices.Contains(got, linkDir) || !slices.Contains(got, wantReal) {
		t.Errorf("MountDirs = %v; want %s and %s", got, linkDir, wantReal)
	}
}
