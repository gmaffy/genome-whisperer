# Installing genome-whisperer for multiple users (step by step)

These steps install one shared copy of genome-whisperer and its dependencies on
a server, for everyone in the `plennegy_research` group. Every build of
genome-whisperer goes in its own version directory, and a `current` link selects
the one people run, so updating and rolling back are a single link change.

All commands assume the group `plennegy_research`, GATK 4.6.2.0, and the
repository checked out at `~/tools/genome-whisperer`. Change them to suit.

## Layout

| What | Path |
|---|---|
| Install root | `/opt/genome-whisperer` |
| One directory per build | `/opt/genome-whisperer/<version>/bin/genome-whisperer` |
| Active version (link) | `/opt/genome-whisperer/current` → `<version>` |
| Command on everyone's PATH | `/usr/local/bin/genome-whisperer` → `/opt/genome-whisperer/current/bin/genome-whisperer` |
| snpEff (shared by all versions) | `/opt/genome-whisperer/deps/snpEff` |
| GATK | `/opt/genome-whisperer/deps/gatk-4.6.2.0` |
| GLnexus (optional) | `/opt/genome-whisperer/deps/glnexus/glnexus_cli` |
| Other `/usr/local/bin` links | `snpEff`, `gatk`, `glnexus_cli` |
| Java 17 (for GATK) | `/usr/lib/jvm/java-17-openjdk-amd64` |
| Login umask file (optional) | `/etc/profile.d/genome-whisperer-umask.sh` |

`<version>` is the output of `git describe --tags --always`. On a tagged
release commit it is just the tag, e.g. `v3.0.0`; on a later commit it is the last
tag, the number of commits since it and the commit, e.g. `v3.0.0-4-gabc1234`. It is
unique per commit, which matters because the binary itself reports only the release
(`genome-whisperer --version` prints `genome-whisperer 3.0.0`).

Only `deps/snpEff` is writable by the group (so members can build snpEff
databases). The install root and every version directory belong to root, so
nobody can overwrite a release or repoint `current` by accident.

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
  samtools bcftools tabix \
  bwa bwa-mem2 bowtie2 minimap2 \
  ncbi-blast+ bedtools seqtk gffread megahit \
  default-jre-headless openjdk-17-jre-headless \
  r-base-core r-cran-ggplot2 r-cran-gplots \
  python3 curl unzip git
```

What they are for:

| Packages | Used by |
|---|---|
| `samtools`, `bcftools`, `tabix` | Alignment, variant calling, marker design |
| `bwa`, `bwa-mem2`, `bowtie2`, `minimap2` | Read alignment. `bwa` also builds the classic BWA index Parabricks needs |
| `ncbi-blast+` | `GetProtPrgTopHits` (PRGdb hits) |
| `bedtools`, `seqtk`, `gffread`, `megahit` | `GoPan` |
| `default-jre-headless` | snpEff |
| `openjdk-17-jre-headless` | GATK 4.6 (it needs Java 17; the default Java is newer) |
| `r-base-core`, `r-cran-ggplot2`, `r-cran-gplots` | BQSR quality plots (GATK `AnalyzeCovariates`) |
| `python3`, `curl`, `unzip`, `git` | GATK launcher, downloads, building |

## 2. R package for the BQSR plots

GATK's plotting script loads `ggplot2`, `gplots`, `grid`, `tools` and `gsalib`.
`grid` and `tools` come with R, and step 1 installed `ggplot2` and `gplots`.
`gsalib` is not packaged by Ubuntu, so install it from CRAN. Use `sudo` so it
goes into the system library (`/usr/local/lib/R/site-library`) and every user's
runs can find it:

```bash
sudo Rscript -e 'install.packages("gsalib", repos="https://cloud.r-project.org")'
```

Check all three:

```bash
Rscript -e 'for (p in c("ggplot2","gplots","gsalib")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
```

Each should print `TRUE`. Without them, CPU BQSR still recalibrates; only the
QC plot PDF is missing. The GPU route never draws this plot.

## 3. Install directories

```bash
sudo install -d -o root -g plennegy_research -m 0755 /opt/genome-whisperer /opt/genome-whisperer/deps
```

## 4. Build and install a version of genome-whisperer

Build as yourself, not with sudo, from a clean, committed checkout:

```bash
cd ~/tools/genome-whisperer
git fetch --tags
git status                                     # should show nothing to commit
VER=$(git describe --tags --always --dirty)    # e.g. v3.0.0, or v3.0.0-4-gabc1234 after the tag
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

Point `current` at it. The new link is made under a temporary name and renamed
over the old one, so `current` is never missing, even for a run that starts
mid-switch:

```bash
cd /opt/genome-whisperer
sudo ln -sfn $VER current.new && sudo mv -T current.new current
```

Put it on everyone's PATH. This is needed once only: the link follows `current`,
so later updates do not touch it.

```bash
sudo ln -sfn /opt/genome-whisperer/current/bin/genome-whisperer /usr/local/bin/genome-whisperer
```

## 5. snpEff

genome-whisperer finds `snpEff.config` by following the `snpEff` link on the
PATH, and writes new databases beside it. So snpEff must be a real install
reached through a link (not a wrapper script), and writable by the group.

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
# The stock launcher looks for snpEff.jar one folder above the path it was run
# from, without following links, so through /usr/local/bin it would look for
# /usr/local/snpEff.jar. Make it follow its own link:
sudo sed -i '/^jardir=/{/readlink/!s|dirname "\$0"|dirname "$(readlink -f "$0")"|}' \
  /opt/genome-whisperer/deps/snpEff/scripts/snpEff
sudo ln -sfn /opt/genome-whisperer/deps/snpEff/scripts/snpEff /usr/local/bin/snpEff
rm /tmp/snpEff.zip
snpEff -version                         # should print e.g. "SnpEff 5.4c ..."
```

If the download fails, the URL has probably moved again: download
`snpEff_latest_core.zip` from the snpEff website and continue from `unzip`.

## 6. GATK and its Java 17 launcher

```bash
cd /tmp
curl -fL -o gatk.zip https://github.com/broadinstitute/gatk/releases/download/4.6.2.0/gatk-4.6.2.0.zip
unzip -q gatk.zip                       # creates /tmp/gatk-4.6.2.0
sudo mv /tmp/gatk-4.6.2.0 /opt/genome-whisperer/deps/gatk-4.6.2.0
sudo chgrp -R plennegy_research /opt/genome-whisperer/deps/gatk-4.6.2.0
sudo chmod -R g+rX,o+rX /opt/genome-whisperer/deps/gatk-4.6.2.0
rm /tmp/gatk.zip

sudo tee /usr/local/bin/gatk >/dev/null <<'EOF'
#!/usr/bin/env bash
export JAVA_HOME=/usr/lib/jvm/java-17-openjdk-amd64
export PATH="$JAVA_HOME/bin:$PATH"
exec /opt/genome-whisperer/deps/gatk-4.6.2.0/gatk "$@"
EOF
sudo chmod 0755 /usr/local/bin/gatk
```

## 7. Optional: GLnexus

Only needed for `--merger glnexus`.

```bash
sudo install -d -o root -g plennegy_research -m 0755 /opt/genome-whisperer/deps/glnexus
sudo curl -fL -o /opt/genome-whisperer/deps/glnexus/glnexus_cli \
  https://github.com/dnanexus-rnd/GLnexus/releases/download/v1.4.1/glnexus_cli
sudo chmod 0755 /opt/genome-whisperer/deps/glnexus/glnexus_cli
sudo ln -sfn /opt/genome-whisperer/deps/glnexus/glnexus_cli /usr/local/bin/glnexus_cli
```

## 8. Optional: GPU (Parabricks) and DeepVariant

Give each GPU or DeepVariant user access to Docker. **Membership in the `docker`
group is equivalent to root access**, so add only people you trust with that:

```bash
sudo usermod -aG docker <username>
```

Pull the Parabricks image once now, so nobody's first `--gpu` run has to
download 7.5 GB:

```bash
sudo docker pull nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1
```

Parabricks' `fq2bam` needs a classic BWA index (a bwa-mem2 index is a different
format). Build one for each reference. Run it on the real FASTA file, not on a
symlink: Parabricks follows the link and looks for the index beside the real file.

```bash
genome-whisperer PrepareFastaFile --reference /data/genomes/<species>/<version>/assembly/<genome>.fa -t 16
```

Without `--aligner` it builds an index for every aligner that is installed (bwa,
bwa-mem2, bowtie2, pbmm2) plus the `.fai`, `.dict` and BLAST database, and prints a
summary. The classic BWA index takes about 15 minutes and 1.4 GB for a tomato-sized
genome; add `--aligner bwa-mem` to build only that one. Existing indexes are checked
against the reference's sequence names and lengths and rebuilt if they are
incomplete, corrupt or from a different assembly. Indexes are built under a
temporary name and renamed into place, so an interrupted run can simply be re-run.

## 9. Optional: keep the group's files editable by everyone in it

Members of the group then create group-writable files (umask 002) at login, so
shared outputs stay editable by the team.

```bash
sudo tee /etc/profile.d/genome-whisperer-umask.sh >/dev/null <<'EOF'
if id -nG 2>/dev/null | tr ' ' '\n' | grep -qx 'plennegy_research'; then
    umask 002
fi
EOF
sudo chmod 0644 /etc/profile.d/genome-whisperer-umask.sh
```

## 10. Check the install

```bash
readlink -f /usr/local/bin/genome-whisperer     # should end in /opt/genome-whisperer/<version>/bin/genome-whisperer
for t in genome-whisperer samtools bcftools tabix bgzip bwa bwa-mem2 bowtie2 minimap2 \
         blastp bedtools seqtk gffread megahit java gatk snpEff Rscript docker nvidia-smi; do
  printf '%-18s %s\n' "$t" "$(command -v $t || echo MISSING)"
done
gatk --version
snpEff -version
Rscript -e 'for (p in c("ggplot2","gplots","gsalib")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'
```

`docker` and `nvidia-smi` matter only for GPU and DeepVariant users.

## 11. Give users access

```bash
sudo usermod -aG plennegy_research <username>
```

Users added to a group must log out and back in before it takes effect.

---

## Managing versions

### Update to a new version

```bash
cd ~/tools/genome-whisperer && git pull
```

Then repeat step 4. The previous version stays in `/opt/genome-whisperer/`.
Runs already in progress keep using the old binary; new runs pick up the new one.

### Roll back to an earlier version

```bash
ls /opt/genome-whisperer/                       # installed versions, plus current and deps
cd /opt/genome-whisperer
sudo ln -sfn <older-version> current.new && sudo mv -T current.new current
```

### Run a specific version without switching

Useful for testing a new build before pointing `current` at it:

```bash
/opt/genome-whisperer/<version>/bin/genome-whisperer AlignReads ...
```

### Remove an old version

```bash
readlink /opt/genome-whisperer/current          # make sure it is not the active one
sudo rm -rf /opt/genome-whisperer/<old-version>
```

## Not covered here

- pbmm2 and pbmarkdup (PacBio long-read alignment on the CPU).
- MaSuRCA and MAC2.0 (`GoPan`).
- Reference genomes and snpEff/PRGdb databases.

Install any of these under `/opt/genome-whisperer/deps/` and link the command
into `/usr/local/bin/` if needed.
