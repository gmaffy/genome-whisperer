# Installing genome-whisperer with Environment Modules (step by step)

This installs one shared copy of genome-whisperer and its tools under
`/opt/genome-whisperer` and makes them available with **Environment Modules**
(`module load` / `module add`), the way HPC clusters provide software. Nothing is
linked into `/usr/local/bin`: a user who runs `module load genome-whisperer` gets
genome-whisperer, snpEff, GATK and GLnexus on their PATH, straight from `/opt`, and
`module unload` takes them off again.

Every build of genome-whisperer goes in its own version directory and gets its own
module, so several versions can be installed at once and anyone can pick one:
`module load genome-whisperer/v3.0.0`.

This is an alternative to [`step-by-step-gw-installation.md`](step-by-step-gw-installation.md),
which links commands into `/usr/local/bin` instead. Use one or the other; if you are
moving from that setup, see [Migrating from the /usr/local/bin setup](#migrating-from-the-usrlocalbin-setup).

**Shortcut:** `sudo scripts/install-modules.sh` runs every step below in order. It
skips each step whose result is already there, so you can re-run it safely. After a
`git pull`, `sudo scripts/install-modules.sh --skip-apt` installs the new version and
makes it the default; add `--no-default` to install it without making it the default.
Also: `--glnexus` installs GLnexus (step 7), `--umask` does step 11, and `--help` lists
everything. It never overwrites an existing `.common` modulefile, so local edits are
kept. It also removes the `/usr/local/bin` links and the `current` link left by the
other setup. The steps below are the same install done by hand.

All commands assume the group `plennegy_research`, GATK 4.7.0.0, and the repository
checked out at `~/tools/genome-whisperer`. Change them to suit.

## Layout

| What | Path |
|---|---|
| Install root | `/opt/genome-whisperer` |
| One directory per build | `/opt/genome-whisperer/<version>/bin/genome-whisperer` |
| snpEff (shared by all versions) | `/opt/genome-whisperer/deps/snpEff` (launcher in `scripts/`) |
| GATK | `/opt/genome-whisperer/deps/gatk-4.7.0.0` |
| bwa-mem2 | `/opt/genome-whisperer/deps/bwa-mem2-2.2.1_x64-linux` |
| pbmm2 | `/opt/genome-whisperer/deps/pbmm2/pbmm2` |
| GLnexus (optional) | `/opt/genome-whisperer/deps/glnexus/glnexus_cli` |
| Modulefiles | `/opt/genome-whisperer/modulefiles/genome-whisperer/` |
| Module search path (system-wide) | `/etc/environment-modules/modulespath` |
| Login umask file (optional) | `/etc/profile.d/genome-whisperer-umask.sh` |

Loading the module prepends these to `PATH`:

```
/opt/genome-whisperer/<version>/bin        genome-whisperer
/opt/genome-whisperer/deps/snpEff/scripts  snpEff, snpSift
/opt/genome-whisperer/deps/gatk-4.7.0.0    gatk
/opt/genome-whisperer/deps/bwa-mem2-2.2.1_x64-linux   bwa-mem2
/opt/genome-whisperer/deps/pbmm2           pbmm2
/opt/genome-whisperer/deps/glnexus         glnexus_cli
```

`<version>` is the output of `git describe --tags --always`: on a tagged release
commit just the tag (`v3.0.0`), on a later commit the tag, the number of commits
since it and the commit (`v3.0.0-4-gabc1234`).

Why snpEff runs from its own `scripts/` directory and is never linked elsewhere: its
launcher finds `snpEff.jar` one directory above the path it is started from, without
following links, so a link in another directory breaks it. genome-whisperer finds
`snpEff.config` (and the `data/` directory `CreateSnpEffDB` writes to) the same way,
one directory above the `snpEff` it finds on the PATH.

Only `deps/snpEff` is writable by the group (so members can build snpEff databases).
Everything else belongs to root, so nobody can overwrite a release by accident.

## Prerequisites

- Ubuntu with `sudo`.
- Go 1.27.4 or newer at `/usr/local/go/bin/go` (needed only to build genome-whisperer).
- Docker with the NVIDIA Container Toolkit, if anyone will use `--gpu` (Parabricks)
  or DeepVariant.

---

## 1. System packages

```bash
sudo apt-get update
sudo apt-get install -y --no-install-recommends \
  environment-modules \
  samtools bcftools tabix \
  bwa bowtie2 minimap2 \
  ncbi-blast+ bedtools seqtk gffread megahit \
  default-jre-headless \
  r-base-core r-cran-ggplot2 r-cran-gplots \
  python3 curl unzip bzip2 git
```

| Packages | Used by |
|---|---|
| `environment-modules` | The `module` command (installs `/etc/profile.d/modules.sh`) |
| `samtools`, `bcftools`, `tabix` | Alignment, variant calling, marker design |
| `bwa`, `bowtie2`, `minimap2` | Read alignment. `bwa` also builds the classic BWA index Parabricks needs. bwa-mem2 comes from its upstream release instead (step 6b) |
| `ncbi-blast+` | `GetProtPrgTopHits` (PRGdb hits) |
| `bedtools`, `seqtk`, `gffread`, `megahit` | `GoPan` |
| `default-jre-headless` | Java for snpEff and GATK (Java 25 on Ubuntu 26.04) |
| `r-base-core`, `r-cran-ggplot2`, `r-cran-gplots` | BQSR quality plots (GATK `AnalyzeCovariates`) |
| `python3`, `curl`, `unzip`, `bzip2`, `git` | GATK launcher, downloads, building |

These stay in `/usr/bin` and are on everyone's PATH without a module.

**Java and GATK.** GATK's documentation lists Java 17. GATK 4.7.0.0 was tested on
this server with the default Java 25: HaplotypeCaller, BaseRecalibrator and
GenotypeGVCFs all ran and Intel's native acceleration loaded. Java 25 prints a
warning that native access "will be blocked in a future release"; it is harmless
for now. If a later Java blocks it, install `openjdk-17-jre-headless` and put
`prepend-path PATH /usr/lib/jvm/java-17-openjdk-amd64/bin` in the module's
`.common` file (step 8).

Open a new shell after this step so the `module` command is defined (`type module`
should say it is a function).

## 2. R package for the BQSR plots

GATK's plotting script loads `ggplot2`, `gplots`, `grid`, `tools` and `gsalib`.
`gsalib` is not packaged by Ubuntu; install it from CRAN into the system library:

```bash
sudo Rscript -e 'install.packages("gsalib", repos="https://cloud.r-project.org")'
Rscript -e 'for (p in c("ggplot2","gplots","gsalib")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
```

Each should print `TRUE`. Without them CPU BQSR still recalibrates; only the QC plot
PDF is missing.

## 3. Install directories

```bash
sudo install -d -o root -g plennegy_research -m 0755 \
  /opt/genome-whisperer /opt/genome-whisperer/deps \
  /opt/genome-whisperer/modulefiles /opt/genome-whisperer/modulefiles/genome-whisperer
```

## 4. Build and install a version of genome-whisperer

Build as yourself, not with sudo, from a clean, committed checkout:

```bash
cd ~/tools/genome-whisperer
git fetch --tags
git status                                     # should show nothing to commit
VER=$(git describe --tags --always --dirty)    # e.g. v3.0.0
echo "$VER"                                    # stop if it ends in -dirty: commit first
/usr/local/go/bin/go build -o /tmp/genome-whisperer-$VER .
```

Install it into its own directory:

```bash
sudo install -d -o root -g plennegy_research -m 0755 /opt/genome-whisperer/$VER/bin
sudo install -o root -g plennegy_research -m 0755 /tmp/genome-whisperer-$VER \
  /opt/genome-whisperer/$VER/bin/genome-whisperer
rm /tmp/genome-whisperer-$VER
```

Its module is added in step 8.

## 5. snpEff

```bash
cd /tmp
curl -fL -o snpEff.zip https://snpeff.odsp.astrazeneca.com/versions/snpEff_latest_core.zip
unzip -q snpEff.zip                     # creates /tmp/snpEff
sudo mv /tmp/snpEff /opt/genome-whisperer/deps/snpEff
sudo mkdir -p /opt/genome-whisperer/deps/snpEff/data
sudo chgrp -R plennegy_research /opt/genome-whisperer/deps/snpEff
sudo chmod -R g+rwX /opt/genome-whisperer/deps/snpEff
sudo find /opt/genome-whisperer/deps/snpEff -type d -exec chmod g+s {} +
sudo chmod 0755 /opt/genome-whisperer/deps/snpEff/scripts/snpEff
rm /tmp/snpEff.zip
```

No link and no launcher change are needed: the module runs it from `scripts/`. If the
download fails, the URL has probably moved: download `snpEff_latest_core.zip` from
the snpEff website and continue from `unzip`.

## 6. GATK

```bash
cd /tmp
curl -fL -o gatk.zip https://github.com/broadinstitute/gatk/releases/download/4.7.0.0/gatk-4.7.0.0.zip
unzip -q gatk.zip                       # creates /tmp/gatk-4.7.0.0
sudo mv /tmp/gatk-4.7.0.0 /opt/genome-whisperer/deps/gatk-4.7.0.0
sudo chgrp -R plennegy_research /opt/genome-whisperer/deps/gatk-4.7.0.0
sudo chmod -R g+rX,o+rX /opt/genome-whisperer/deps/gatk-4.7.0.0
rm /tmp/gatk.zip
```

No wrapper is needed: `gatk` runs on the default Java (see step 1).

## 6b. bwa-mem2

The upstream release, rather than Ubuntu's package. It is a small `bwa-mem2` launcher
that runs the build matching the CPU (`bwa-mem2.avx512bw`, `.avx2`, and so on), which it
finds in its own directory, so the module puts that directory on the PATH.

```bash
cd /tmp
curl -fL -o bwa-mem2.tar.bz2 \
  https://github.com/bwa-mem2/bwa-mem2/releases/download/v2.2.1/bwa-mem2-2.2.1_x64-linux.tar.bz2
tar -xjf bwa-mem2.tar.bz2               # creates /tmp/bwa-mem2-2.2.1_x64-linux
sudo mv /tmp/bwa-mem2-2.2.1_x64-linux /opt/genome-whisperer/deps/
sudo chown -R root:plennegy_research /opt/genome-whisperer/deps/bwa-mem2-2.2.1_x64-linux
sudo chmod -R go-w,a+rX /opt/genome-whisperer/deps/bwa-mem2-2.2.1_x64-linux
rm /tmp/bwa-mem2.tar.bz2
```

## 6c. pbmm2

PacBio's long-read aligner (`--aligner pbmm2`), released as a single binary:

```bash
sudo install -d -o root -g plennegy_research -m 0755 /opt/genome-whisperer/deps/pbmm2
sudo curl -fL -o /opt/genome-whisperer/deps/pbmm2/pbmm2 \
  https://github.com/PacificBiosciences/pbmm2/releases/download/v26.2.0/pbmm2
sudo chown root:plennegy_research /opt/genome-whisperer/deps/pbmm2/pbmm2
sudo chmod 0755 /opt/genome-whisperer/deps/pbmm2/pbmm2
```

## 7. Optional: GLnexus

Only needed for `--merger glnexus`.

```bash
sudo install -d -o root -g plennegy_research -m 0755 /opt/genome-whisperer/deps/glnexus
sudo curl -fL -o /opt/genome-whisperer/deps/glnexus/glnexus_cli \
  https://github.com/dnanexus-rnd/GLnexus/releases/download/v1.4.1/glnexus_cli
sudo chmod 0755 /opt/genome-whisperer/deps/glnexus/glnexus_cli
```

## 8. Modulefiles

All versions share one modulefile, `.common`. Each version's modulefile is a
two-line stub that reads it, and the version comes from the stub's name. Adding a
version is then a one-line copy, and changing a tool (say, a new GATK) is a one-line
edit to `.common`.

The shared modulefile:

```bash
sudo tee /opt/genome-whisperer/modulefiles/genome-whisperer/.common >/dev/null <<'EOF'
#%Module1.0
# Shared by every genome-whisperer version: the version is the modulefile's name.
set version [file tail [module-info name]]
set root    /opt/genome-whisperer

module-whatis "genome-whisperer $version. Genomics toolkit created by Godwin Mafireyi"
conflict genome-whisperer

if {![file isdirectory $root/$version/bin]} {
    error "genome-whisperer $version is not installed in $root/$version"
}

prepend-path PATH $root/deps/glnexus
prepend-path PATH $root/deps/gatk-4.7.0.0
prepend-path PATH $root/deps/bwa-mem2-2.2.1_x64-linux
prepend-path PATH $root/deps/pbmm2
prepend-path PATH $root/deps/snpEff/scripts
prepend-path PATH $root/$version/bin
setenv GENOME_WHISPERER_VERSION $version

# Scratch for temporary files, chosen on each machine: the path in
# /etc/genome-whisperer/tmpdir if set, else /scratch/gw, else /var/tmp
# (the first that exists and is writable). pushenv restores the user's own
# TMPDIR when the module is unloaded. See docs/server-tuning.md.
set tmpCandidates {}
if {[file readable /etc/genome-whisperer/tmpdir]} {
    set fh [open /etc/genome-whisperer/tmpdir]
    lappend tmpCandidates [string trim [read $fh]]
    close $fh
}
lappend tmpCandidates /scratch/gw /var/tmp
foreach d $tmpCandidates {
    if {$d ne "" && [file isdirectory $d] && [file writable $d]} {
        pushenv GENOME_WHISPERER_TMPDIR $d
        pushenv TMPDIR $d
        break
    }
}
EOF
```

The last block picks the directory for temporary files on each machine; see
[docs/server-tuning.md](docs/server-tuning.md#choosing-the-directory-per-machine).
On this server create it first: `sudo install -d -m 1777 /scratch/gw`.

`conflict genome-whisperer` stops two versions being loaded at once; use
`module switch` to change versions.

The module for the version installed in step 4 (`$VER`, e.g. `v3.0.0`):

```bash
printf '#%%Module1.0\nsource [file join [file dirname $ModulesCurrentModulefile] .common]\n' \
  | sudo tee /opt/genome-whisperer/modulefiles/genome-whisperer/$VER >/dev/null
```

The default, which a plain `module load genome-whisperer` loads:

```bash
printf '#%%Module1.0\nset ModulesVersion "%s"\n' "$VER" \
  | sudo tee /opt/genome-whisperer/modulefiles/genome-whisperer/.version >/dev/null
```

## 9. Make the modules available to everyone

Add the directory to the system-wide module search path:

```bash
grep -qx /opt/genome-whisperer/modulefiles /etc/environment-modules/modulespath \
  || echo /opt/genome-whisperer/modulefiles | sudo tee -a /etc/environment-modules/modulespath
```

It applies to new login shells. In the current shell, run
`module use /opt/genome-whisperer/modulefiles` to try it straight away.

## 10. Optional: GPU (Parabricks) and DeepVariant

Give each GPU or DeepVariant user access to Docker. **Membership in the `docker`
group is equivalent to root access**, so add only people you trust with that:

```bash
sudo usermod -aG docker <username>
```

Pull the Parabricks image once now, so nobody's first `--gpu` run has to download
7.5 GB:

```bash
sudo docker pull nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1
```

Parabricks' `fq2bam` needs a classic BWA index (a bwa-mem2 index is a different
format). Build one for each reference, on the real FASTA file rather than a symlink:

```bash
module load genome-whisperer
genome-whisperer PrepareFastaFile --reference /data/genomes/<species>/<version>/assembly/<genome>.fa -t 16
```

Without `--aligner` it builds an index for every aligner that is installed (bwa,
bwa-mem2, bowtie2, pbmm2) plus the `.fai`, `.dict` and BLAST database, and prints a
summary. The classic BWA index takes about 15 minutes and 1.4 GB for a tomato-sized
genome; add `--aligner bwa-mem` to build only that one. Existing indexes are checked
against the reference's sequence names and lengths and rebuilt if they are
incomplete, corrupt or from a different assembly. Indexes are built under a
temporary name and renamed into place, so an interrupted run can simply be re-run.

## 11. Optional: keep the group's files editable by everyone in it

```bash
sudo tee /etc/profile.d/genome-whisperer-umask.sh >/dev/null <<'EOF'
if id -nG 2>/dev/null | tr ' ' '\n' | grep -qx 'plennegy_research'; then
    umask 002
fi
EOF
sudo chmod 0644 /etc/profile.d/genome-whisperer-umask.sh
```

## 12. Check the install

In a new login shell:

```bash
module avail genome-whisperer          # genome-whisperer/v3.0.0(default)
module load genome-whisperer
for t in genome-whisperer snpEff gatk glnexus_cli samtools bcftools bwa bwa-mem2 pbmm2 java Rscript; do
  printf '%-18s %s\n' "$t" "$(command -v $t || echo MISSING)"
done
genome-whisperer --version             # genome-whisperer 3.0.0
snpEff -version                        # SnpEff 5.4c ...
gatk --version                         # The Genome Analysis Toolkit (GATK) v4.7.0.0
module unload genome-whisperer
```

`genome-whisperer`, `snpEff`, `gatk`, `bwa-mem2`, `pbmm2` and `glnexus_cli` should resolve to
`/opt/genome-whisperer/...`, and disappear from the PATH after `module unload`.

## 13. Give users access

```bash
sudo usermod -aG plennegy_research <username>
```

Users added to a group must log out and back in before it takes effect.

---

## Using the module

```bash
module avail                               # what is installed; (default) marks the default
module load genome-whisperer               # the default version (module add works too)
module load genome-whisperer/v3.0.0        # a specific version
module switch genome-whisperer/v3.1.0      # change version in this shell
module list                                # what is loaded
module whatis genome-whisperer             # one-line description
module unload genome-whisperer
```

To load it in every new shell, add `module load genome-whisperer` to `~/.bashrc`.

### In scripts and batch jobs

Modules exist only in shells that set them up. Login shells do; scripts run by
`bash script.sh`, cron jobs and `sudo` may not. Start scripts with:

```bash
#!/usr/bin/env bash
source /etc/profile.d/modules.sh
module load genome-whisperer/v3.0.0        # pin the version for reproducible runs
```

Pinning the version in pipelines means a later change of default does not change
what an existing pipeline runs.

---

## Managing versions

### Add a new version

```bash
cd ~/tools/genome-whisperer && git pull
```

Repeat step 4, then add its module (the stub from step 8):

```bash
printf '#%%Module1.0\nsource [file join [file dirname $ModulesCurrentModulefile] .common]\n' \
  | sudo tee /opt/genome-whisperer/modulefiles/genome-whisperer/$VER >/dev/null
```

It is now loadable as `genome-whisperer/$VER`, while the default stays where it was,
so it can be tested before anyone gets it by default.

### Change the default (or roll back)

```bash
printf '#%%Module1.0\nset ModulesVersion "%s"\n' "<version>" \
  | sudo tee /opt/genome-whisperer/modulefiles/genome-whisperer/.version >/dev/null
```

Shells that already loaded a version keep it until they reload; new loads get the new
default.

### Remove an old version

```bash
cat /opt/genome-whisperer/modulefiles/genome-whisperer/.version   # make sure it is not the default
sudo rm /opt/genome-whisperer/modulefiles/genome-whisperer/<old-version>
sudo rm -rf /opt/genome-whisperer/<old-version>
```

### Upgrade a tool

Install the new tool beside the old one under `deps/` (for example
`deps/gatk-4.8.0.0`), then change its line in `.common`. Every version's module
picks it up at its next load.

---

## Migrating from the /usr/local/bin setup

If [`step-by-step-gw-installation.md`](step-by-step-gw-installation.md) was followed
before, remove its links so that only the module provides these commands:

```bash
ls -la /usr/local/bin                    # see what is there first
sudo rm -f /usr/local/bin/genome-whisperer /usr/local/bin/snpEff \
           /usr/local/bin/gatk /usr/local/bin/glnexus_cli
sudo rm -f /opt/genome-whisperer/current   # the module's .version file replaces it
```

The version directories under `/opt/genome-whisperer` and everything in `deps/` stay
as they are. If the snpEff launcher was edited to follow symlinks, that edit is
harmless and can stay.

## Not covered here

- pbmarkdup (duplicate marking for PacBio long reads).
- MaSuRCA and MAC2.0 (`GoPan`).
- Reference genomes and snpEff/PRGdb databases.

Install any of these under `/opt/genome-whisperer/deps/` and add a
`prepend-path PATH ...` line for them to `.common`.
