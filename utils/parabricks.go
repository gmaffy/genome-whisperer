package utils

// NVIDIA Parabricks backend.
//
// Parabricks is a GPU implementation of the GATK and DeepVariant tools this
// pipeline already runs on the CPU. It is used as a drop-in backend: a step that
// runs on the GPU writes exactly the file the CPU step would have written, at
// the same path, so the resume, merge and filter code downstream cannot tell
// which backend produced it.
//
// Everything Parabricks-specific lives here: deciding whether this machine can
// run it (ResolveParabricks), building the container command line (DockerArgs)
// and sharing the GPUs between concurrent jobs (Run).

import (
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"sort"
	"strconv"
	"strings"

	"github.com/fatih/color"
)

// Requirements from the Parabricks installation guide (v4.8.0). Kept as named
// constants so moving to a new Parabricks release is a one-line change each.
const (
	// ParabricksImageRepo is the NGC repository the container is pulled from.
	ParabricksImageRepo = "nvcr.io/nvidia/clara/clara-parabricks"
	// DefaultParabricksVersion is the container tag used when none is given.
	DefaultParabricksVersion = "4.8.0-1"

	// pbMinGPUMemMiB is the least GPU memory any Parabricks tool runs in.
	pbMinGPUMemMiB = 16 * 1024
	// pbFullMemMiB is what haplotypecaller and minimap2 need without their
	// low-memory modes. Between the two figures those modes are switched on.
	pbFullMemMiB = 18 * 1024
	// pbMinComputeCap is the oldest supported CUDA architecture (sm_75, Turing).
	pbMinComputeCap = 7.5
	// pbMinDriverMajor is the oldest driver branch compatible with the CUDA
	// release the container is built against.
	pbMinDriverMajor = 535
	// pbRecommendedHostRAMGB is the documented host memory for a two-GPU run.
	// Below it the run is still attempted, with a warning.
	pbRecommendedHostRAMGB = 100
)

// GPUMode is the value of --gpu.
type GPUMode string

const (
	GPUOff  GPUMode = "off"  // never use Parabricks
	GPUAuto GPUMode = "auto" // use it when this machine qualifies, otherwise the CPU
	GPUOn   GPUMode = "on"   // require it: fail when this machine does not qualify
)

// ParseGPUMode validates a --gpu value.
func ParseGPUMode(s string) (GPUMode, error) {
	switch m := GPUMode(strings.ToLower(strings.TrimSpace(s))); m {
	case GPUOff, GPUAuto, GPUOn:
		return m, nil
	case "":
		return GPUOff, nil
	default:
		return "", fmt.Errorf("--gpu must be off, auto or on, got %q", s)
	}
}

// ParabricksConfig is what the command line asks for.
type ParabricksConfig struct {
	Mode       GPUMode
	Version    string // container tag; empty means DefaultParabricksVersion
	GPUsPerJob int    // GPUs given to each pbrun job; <1 means 1
	LowMemory  bool   // force the low-memory modes on
}

// GPUInfo is one GPU as nvidia-smi reports it.
type GPUInfo struct {
	Index       int
	Name        string
	MemoryMiB   int
	ComputeCap  float64
	DriverMajor int
	MIG         bool
}

func (g GPUInfo) String() string {
	return fmt.Sprintf("GPU %d %s (%d GB, sm_%d)", g.Index, g.Name, g.MemoryMiB/1024, int(g.ComputeCap*10+0.5))
}

// Parabricks is the resolved backend. The zero value and a nil pointer both mean
// "disabled", so code that never resolved one can pass it around safely.
type Parabricks struct {
	Enabled bool
	// Required is set for --gpu on. A step that cannot run on the GPU is then an
	// error rather than a silent fall back to the CPU.
	Required   bool
	Image      string
	GPUs       []GPUInfo // the GPUs that qualified
	GPUsPerJob int
	LowMemory  bool
	// DirectCram lets fq2bam write the RGMD cram itself in data-dir mode,
	// skipping the BAM → CRAM conversion. Off by default: the CPU route writes
	// CRAM 3.0 with samtools, and Parabricks does not document which CRAM
	// version it writes.
	DirectCram bool
	// Reason says why the backend is on or off, for the run log.
	Reason string

	// slots holds one entry per concurrent job: the comma-separated device ids
	// that job owns. A job takes an entry for as long as its container runs.
	slots chan string
}

// Active reports whether steps should run on the GPU.
func (p *Parabricks) Active() bool { return p != nil && p.Enabled }

// MustUseGPU reports whether falling back to the CPU is forbidden.
func (p *Parabricks) MustUseGPU() bool { return p != nil && p.Enabled && p.Required }

// Concurrency is how many pbrun jobs can run at once.
func (p *Parabricks) Concurrency() int {
	if !p.Active() || p.slots == nil {
		return 0
	}
	return cap(p.slots)
}

// Summary is the one-line description printed at the start of a run.
func (p *Parabricks) Summary() string {
	if !p.Active() {
		if p == nil || p.Reason == "" {
			return "GPU: off"
		}
		return "GPU: off (" + p.Reason + ")"
	}
	names := make([]string, 0, len(p.GPUs))
	for _, g := range p.GPUs {
		names = append(names, g.String())
	}
	return fmt.Sprintf("GPU: Parabricks %s on %s; %d GPU(s) per job, %d concurrent job(s), low-memory=%v",
		strings.TrimPrefix(p.Image, ParabricksImageRepo+":"), strings.Join(names, ", "),
		p.GPUsPerJob, p.Concurrency(), p.LowMemory)
}

// Hooks for tests: the real system is consulted through these.
var (
	pbLookPath   = exec.LookPath
	pbCmdOutput  = func(name string, args ...string) ([]byte, error) { return exec.Command(name, args...).CombinedOutput() }
	pbHostMemGiB = totalMemGB
)

// ResolveParabricks decides whether Parabricks can be used on this machine.
//
// With --gpu off it returns a disabled backend without touching the system.
// With auto, a machine that does not qualify gets a disabled backend and a nil
// error; with on, the same machine is an error. Only the first usable answer
// is printed; the caller logs Summary().
func ResolveParabricks(cfg ParabricksConfig) (*Parabricks, error) {
	if cfg.Mode == "" || cfg.Mode == GPUOff {
		return &Parabricks{Reason: "--gpu off"}, nil
	}
	version := strings.TrimSpace(cfg.Version)
	if version == "" {
		version = DefaultParabricksVersion
	}
	perJob := cfg.GPUsPerJob
	if perJob < 1 {
		perJob = 1
	}

	pb, problem := probeParabricks(ParabricksImageRepo+":"+version, perJob, cfg.LowMemory)
	if problem != "" {
		if cfg.Mode == GPUOn {
			return nil, fmt.Errorf("--gpu on, but Parabricks cannot run on this machine: %s", problem)
		}
		return &Parabricks{Reason: problem}, nil
	}
	pb.Required = cfg.Mode == GPUOn
	return pb, nil
}

// probeParabricks runs the checks in order and returns the first reason the
// machine does not qualify, or a ready backend.
func probeParabricks(image string, perJob int, forceLowMem bool) (*Parabricks, string) {
	for _, bin := range []string{"nvidia-smi", "docker"} {
		if _, err := pbLookPath(bin); err != nil {
			return nil, bin + " not found on PATH"
		}
	}

	out, err := pbCmdOutput("nvidia-smi",
		"--query-gpu=index,name,memory.total,compute_cap,driver_version,mig.mode.current",
		"--format=csv,noheader,nounits")
	if err != nil {
		return nil, fmt.Sprintf("nvidia-smi failed: %v %s", err, strings.TrimSpace(string(out)))
	}
	gpus, err := ParseNvidiaSmi(string(out))
	if err != nil {
		return nil, err.Error()
	}
	usable, rejected := QualifyGPUs(gpus)
	for _, r := range rejected {
		color.Yellow("Parabricks: skipping %s\n", r)
	}
	if len(usable) == 0 {
		if len(rejected) > 0 {
			return nil, "no GPU meets the requirements (" + strings.Join(rejected, "; ") + ")"
		}
		return nil, "no NVIDIA GPU found"
	}
	if len(usable) < perJob {
		return nil, fmt.Sprintf("%d GPU(s) per job requested but only %d qualify", perJob, len(usable))
	}

	lowMem := forceLowMem
	for _, g := range usable {
		if g.MemoryMiB < pbFullMemMiB {
			lowMem = true
		}
	}

	if len(usable) == 1 {
		color.Yellow("Parabricks: one GPU found. NVIDIA supports this but recommends two or more.\n")
	}
	if mem := pbHostMemGiB(); mem > 0 && mem < pbRecommendedHostRAMGB {
		color.Yellow("Parabricks: host has %d GB RAM; NVIDIA recommends at least %d GB.\n", mem, pbRecommendedHostRAMGB)
	}

	// The definitive check: the container starts and sees a GPU. This also
	// proves the NVIDIA Container Toolkit is installed, which nothing on the
	// host side can tell reliably. The first run pulls the image.
	fmt.Printf("Checking the Parabricks container %s (the first run downloads it) ...\n", image)
	if vOut, vErr := pbCmdOutput("docker", "run", "--rm", "--gpus", "all", image, "pbrun", "version"); vErr != nil {
		return nil, fmt.Sprintf("the Parabricks container did not start: %v %s", vErr, tailLines(string(vOut), 5))
	}

	return NewParabricks(image, usable, perJob, lowMem), ""
}

// NewParabricks builds an enabled backend over the given GPUs without probing
// the system. ResolveParabricks uses it once the checks pass; tests use it
// directly.
func NewParabricks(image string, gpus []GPUInfo, perJob int, lowMem bool) *Parabricks {
	if perJob < 1 {
		perJob = 1
	}
	pb := &Parabricks{
		Enabled:    true,
		Image:      image,
		GPUs:       gpus,
		GPUsPerJob: perJob,
		LowMemory:  lowMem,
		Reason:     "requirements met",
	}
	pb.initSlots()
	return pb
}

// initSlots splits the qualifying GPUs into groups of GPUsPerJob, one group per
// concurrent job. Leftover GPUs that cannot make a full group are not used.
func (p *Parabricks) initSlots() {
	groups := len(p.GPUs) / p.GPUsPerJob
	if groups < 1 {
		groups = 1
	}
	p.slots = make(chan string, groups)
	for g := 0; g < groups; g++ {
		ids := make([]string, 0, p.GPUsPerJob)
		for _, gpu := range p.GPUs[g*p.GPUsPerJob : min((g+1)*p.GPUsPerJob, len(p.GPUs))] {
			ids = append(ids, strconv.Itoa(gpu.Index))
		}
		p.slots <- strings.Join(ids, ",")
	}
}

// ParseNvidiaSmi reads the CSV ResolveParabricks asks nvidia-smi for:
// index, name, memory.total (MiB), compute_cap, driver_version, mig.mode.current.
func ParseNvidiaSmi(out string) ([]GPUInfo, error) {
	var gpus []GPUInfo
	for _, line := range strings.Split(out, "\n") {
		line = strings.TrimSpace(line)
		if line == "" {
			continue
		}
		f := strings.Split(line, ",")
		for i := range f {
			f[i] = strings.TrimSpace(f[i])
		}
		if len(f) < 5 {
			return nil, fmt.Errorf("unexpected nvidia-smi output: %q", line)
		}
		idx, err := strconv.Atoi(f[0])
		if err != nil {
			return nil, fmt.Errorf("unexpected nvidia-smi GPU index %q", f[0])
		}
		g := GPUInfo{Index: idx, Name: f[1]}
		g.MemoryMiB, _ = strconv.Atoi(f[2])
		g.ComputeCap, _ = strconv.ParseFloat(f[3], 64)
		major, _, _ := strings.Cut(f[4], ".")
		g.DriverMajor, _ = strconv.Atoi(major)
		if len(f) > 5 {
			g.MIG = strings.EqualFold(f[5], "Enabled")
		}
		gpus = append(gpus, g)
	}
	return gpus, nil
}

// QualifyGPUs splits GPUs into the ones Parabricks can use and a reason for
// each one it cannot.
func QualifyGPUs(gpus []GPUInfo) (usable []GPUInfo, rejected []string) {
	for _, g := range gpus {
		switch {
		case g.MIG:
			rejected = append(rejected, g.String()+": MIG mode is not supported")
		case g.MemoryMiB < pbMinGPUMemMiB:
			rejected = append(rejected, fmt.Sprintf("%s: needs at least %d GB of GPU memory", g, pbMinGPUMemMiB/1024))
		case g.ComputeCap > 0 && g.ComputeCap < pbMinComputeCap:
			rejected = append(rejected, fmt.Sprintf("%s: needs compute capability %.1f or newer", g, pbMinComputeCap))
		case g.DriverMajor > 0 && g.DriverMajor < pbMinDriverMajor:
			rejected = append(rejected, fmt.Sprintf("%s: driver %d is older than %d", g, g.DriverMajor, pbMinDriverMajor))
		default:
			usable = append(usable, g)
		}
	}
	return usable, rejected
}

// MountDirs returns the directories that must be visible inside the container
// for the given paths, deduplicated and sorted. Each one is bind-mounted at its
// own path, so file names need no rewriting. A path that is a symlink also
// mounts the directory its target is in, or the container cannot follow it.
func MountDirs(paths ...string) []string {
	seen := map[string]bool{}
	add := func(dir string) {
		if dir == "" || dir == "." {
			return
		}
		if abs, err := filepath.Abs(dir); err == nil {
			dir = abs
		}
		seen[dir] = true
	}
	for _, p := range paths {
		if p == "" {
			continue
		}
		add(filepath.Dir(p))
		if real, err := filepath.EvalSymlinks(p); err == nil {
			add(filepath.Dir(real))
		}
	}
	dirs := make([]string, 0, len(seen))
	for d := range seen {
		dirs = append(dirs, d)
	}
	sort.Strings(dirs)
	return dirs
}

// DockerArgs builds the arguments to docker for one pbrun tool.
//
// devices is the comma-separated GPU ids the job owns. mounts are directories,
// each mounted at the same path inside the container. --user keeps outputs
// owned by the invoking user, and the image needs a writable --workdir or it
// cannot create its temporary directory.
func DockerArgs(image, devices, userSpec, workdir string, mounts []string, tool string, toolArgs ...string) []string {
	args := []string{"run", "--rm", "--gpus", `"device=` + devices + `"`}
	if userSpec != "" {
		args = append(args, "--user", userSpec)
	}
	for _, m := range mounts {
		args = append(args, "-v", m+":"+m)
	}
	if workdir != "" {
		args = append(args, "--workdir", workdir)
	}
	args = append(args, image, "pbrun", tool)
	return append(args, toolArgs...)
}

// Run runs one pbrun tool in the container, waiting for a free GPU group first.
// --num-gpus is added from the backend's settings; the caller passes the
// tool's own arguments only.
func (p *Parabricks) Run(verbose bool, workdir string, mounts []string, tool string, toolArgs ...string) error {
	if !p.Active() {
		return fmt.Errorf("parabricks is not enabled")
	}
	devices := <-p.slots
	defer func() { p.slots <- devices }()

	toolArgs = append(toolArgs, "--num-gpus", strconv.Itoa(p.GPUsPerJob))
	args := DockerArgs(p.Image, devices, CurrentDockerUserSpec(), workdir, mounts, tool, toolArgs...)
	Printf("\n[GPU %s] docker %s\n\n", devices, strings.Join(args, " "))
	return RunExec(verbose, "docker", args...)
}

// CurrentDockerUserSpec is "uid:gid" for docker --user, so files a container
// writes are owned by the user running the pipeline. Empty where there are no
// numeric ids.
func CurrentDockerUserSpec() string {
	uid, gid := os.Getuid(), os.Getgid()
	if uid < 0 || gid < 0 {
		return ""
	}
	return fmt.Sprintf("%d:%d", uid, gid)
}

// totalMemGB reads MemTotal from /proc/meminfo in GiB; 0 if unavailable.
func totalMemGB() int {
	data, err := os.ReadFile("/proc/meminfo")
	if err != nil {
		return 0
	}
	for _, line := range strings.Split(string(data), "\n") {
		if strings.HasPrefix(line, "MemTotal:") {
			fields := strings.Fields(line)
			if len(fields) >= 2 {
				kb, _ := strconv.Atoi(fields[1])
				return kb / (1024 * 1024)
			}
		}
	}
	return 0
}

// tailLines returns the last n non-blank lines of s.
func tailLines(s string, n int) string {
	var lines []string
	for _, l := range strings.Split(s, "\n") {
		if strings.TrimSpace(l) != "" {
			lines = append(lines, l)
		}
	}
	if len(lines) > n {
		lines = lines[len(lines)-n:]
	}
	return strings.Join(lines, "\n")
}
