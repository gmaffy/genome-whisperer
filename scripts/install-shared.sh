#!/usr/bin/env bash
#
# install-shared.sh — install genome-whisperer for every user on this server.
#
# Layout (see step-by-step-gw-installation.md for the same steps by hand):
#   /opt/genome-whisperer/<version>/bin/genome-whisperer   one directory per build;
#                                                         <version> is `git describe`
#   /opt/genome-whisperer/current -> <version>             the version people run
#   /opt/genome-whisperer/deps/snpEff/                     official snpEff, group-writable so any
#                                                         member can build databases (CreateSnpEffDB)
#   /opt/genome-whisperer/deps/gatk-<ver>/                 GATK, run on Java 17 via a wrapper
#   /opt/genome-whisperer/deps/glnexus/                    glnexus_cli (optional, --with-glnexus)
#   /usr/local/bin/genome-whisperer -> /opt/genome-whisperer/current/bin/genome-whisperer
#   /usr/local/bin/{snpEff,gatk[,glnexus_cli]}
#
# Everything else (samtools, bcftools, bwa, R, ...) comes from apt into /usr/bin.
#
# Usage (from the repository root or anywhere):
#   sudo scripts/install-shared.sh [options]
#
# Options:
#   --group NAME           group that owns the install and may write to snpEff   (default: plennegy_research)
#   --gatk-version VER     GATK release to install                               (default: 4.6.2.0)
#   --with-glnexus         also install glnexus_cli (needed for --merger glnexus)
#   --docker-users U1,U2   add these users to the docker group (DeepVariant / Parabricks).
#                          NOTE: docker group membership is equivalent to root access.
#   --group-umask          make members of --group create files group-writable (umask 002)
#                          at login, so shared outputs stay editable by the team
#   --skip-apt             don't install apt packages or the gsalib R package
#   --skip-build           don't rebuild; install the ./genome-whisperer binary already in the repo
#   --no-activate          install the new version but leave `current` where it is
#   --allow-dirty          install even if the checkout has uncommitted changes
#   --activate VERSION     only point `current` at an already-installed VERSION (switch or
#                          roll back), then exit
#   --list                 list installed versions and which one is current, then exit
#   -h, --help             show this help
#
# Re-running is safe: finished steps are skipped and a version that is already
# installed is replaced in place.
# To update genome-whisperer later:  git pull && sudo scripts/install-shared.sh --skip-apt

set -euo pipefail

# ----------------------------------------------------------------- defaults --

GROUP="plennegy_research"
GATK_VERSION="4.6.2.0"
GLNEXUS_VERSION="1.4.1"
WITH_GLNEXUS=0
DOCKER_USERS=""
GROUP_UMASK=0
SKIP_APT=0
SKIP_BUILD=0
NO_ACTIVATE=0
ALLOW_DIRTY=0
ACTIVATE_ONLY=""
LIST_ONLY=0

PREFIX="${GW_PREFIX:-/opt/genome-whisperer}"        # override only for testing
BIN_LINK_DIR="${GW_BIN_LINK_DIR:-/usr/local/bin}"
SNPEFF_URL="${SNPEFF_URL:-https://snpeff.odsp.astrazeneca.com/versions/snpEff_latest_core.zip}"
CRAN_URL="${CRAN_URL:-https://cloud.r-project.org}"
JAVA17_HOME="/usr/lib/jvm/java-17-openjdk-amd64"

APT_PACKAGES=(
    samtools bcftools tabix
    bwa bwa-mem2 bowtie2 minimap2
    ncbi-blast+ bedtools seqtk gffread megahit
    default-jre-headless openjdk-17-jre-headless
    r-base-core r-cran-ggplot2 r-cran-gplots
    python3 curl unzip git
)

# ------------------------------------------------------------------ helpers --

log()  { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33mwarning:\033[0m %s\n' "$*" >&2; }
die()  { printf '\033[1;31merror:\033[0m %s\n' "$*" >&2; exit 1; }

usage() { sed -n '2,/^$/{s/^# \{0,1\}//;p}' "$0"; exit 0; }

# --------------------------------------------------------------------- args --

while [[ $# -gt 0 ]]; do
    case "$1" in
        --group)         GROUP="$2"; shift 2 ;;
        --gatk-version)  GATK_VERSION="$2"; shift 2 ;;
        --with-glnexus)  WITH_GLNEXUS=1; shift ;;
        --docker-users)  DOCKER_USERS="$2"; shift 2 ;;
        --group-umask)   GROUP_UMASK=1; shift ;;
        --skip-apt)      SKIP_APT=1; shift ;;
        --skip-build)    SKIP_BUILD=1; shift ;;
        --no-activate)   NO_ACTIVATE=1; shift ;;
        --allow-dirty)   ALLOW_DIRTY=1; shift ;;
        --activate)      ACTIVATE_ONLY="$2"; shift 2 ;;
        --list)          LIST_ONLY=1; shift ;;
        -h|--help)       usage ;;
        *)               die "unknown option: $1 (see --help)" ;;
    esac
done

# A version directory is anything under $PREFIX with bin/genome-whisperer in it.
list_versions() {
    local cur=""
    [[ -L "$PREFIX/current" ]] && cur="$(readlink "$PREFIX/current")"
    local found=0
    for d in "$PREFIX"/*/; do
        d="${d%/}"; v="${d##*/}"
        [[ "$v" == current || "$v" == deps ]] && continue
        [[ -x "$d/bin/genome-whisperer" ]] || continue
        found=1
        if [[ "$v" == "$cur" ]]; then printf '  * %s (current)\n' "$v"; else printf '    %s\n' "$v"; fi
    done
    [[ $found -eq 1 ]] || echo "  (no versions installed under $PREFIX)"
}

# Point $PREFIX/current at a version. The link is made under a temporary name
# and renamed over the old one, so `current` never disappears, even for a run
# that starts mid-switch.
activate() {
    local ver="$1"
    [[ -x "$PREFIX/$ver/bin/genome-whisperer" ]] || die "version '$ver' is not installed (see --list)"
    ln -sfn "$ver" "$PREFIX/current.new"
    mv -T "$PREFIX/current.new" "$PREFIX/current"
    ln -sfn "$PREFIX/current/bin/genome-whisperer" "$BIN_LINK_DIR/genome-whisperer"
    echo "  current -> $ver"
}

if [[ $LIST_ONLY -eq 1 ]]; then
    echo "Installed genome-whisperer versions in $PREFIX:"
    list_versions
    exit 0
fi

[[ $EUID -eq 0 ]] || die "run with sudo: sudo $0 $*"

if [[ -n "$ACTIVATE_ONLY" ]]; then
    log "Switching genome-whisperer to $ACTIVATE_ONLY"
    activate "$ACTIVATE_ONLY"
    exit 0
fi

getent group "$GROUP" >/dev/null || die "group '$GROUP' does not exist"

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[[ -f "$REPO_DIR/go.mod" ]] || die "can't find the repository root (looked in $REPO_DIR)"

BUILD_USER="${SUDO_USER:-root}"

# ---------------------------------------------------------------- version --
#
# git runs as the user who owns the checkout: as root it would refuse a
# repository it does not own ("dubious ownership").

VER="$(sudo -u "$BUILD_USER" git -C "$REPO_DIR" describe --tags --always --dirty 2>/dev/null || true)"
[[ -n "$VER" ]] || die "could not read the version from git in $REPO_DIR (is it a git checkout?)"
if [[ "$VER" == *-dirty && $ALLOW_DIRTY -eq 0 ]]; then
    die "the checkout has uncommitted changes ($VER). Commit them first, or pass --allow-dirty"
fi
[[ "$VER" != current && "$VER" != deps && "$VER" != */* ]] || die "unusable version name '$VER'"
VER_DIR="$PREFIX/$VER"
echo "Installing genome-whisperer $VER"

# ---------------------------------------------------------------------- apt --

if [[ $SKIP_APT -eq 0 ]]; then
    log "Installing apt packages"
    apt-get update
    DEBIAN_FRONTEND=noninteractive apt-get install -y "${APT_PACKAGES[@]}"

    # GATK's BQSR plot script (AnalyzeCovariates) also needs gsalib, which
    # Ubuntu does not package. Installed as root, it goes into the system
    # library where every user's runs can find it.
    if Rscript -e 'quit(status = !requireNamespace("gsalib", quietly = TRUE))' >/dev/null 2>&1; then
        log "R package gsalib already installed"
    else
        log "Installing R package gsalib from CRAN"
        Rscript -e "install.packages('gsalib', repos = '$CRAN_URL')" \
            || warn "gsalib install failed; CPU BQSR will run but skip its QC plot"
    fi
fi

for t in curl unzip python3; do
    command -v "$t" >/dev/null || die "$t is required (drop --skip-apt or install it)"
done

# ------------------------------------------------------------- directories --
#
# The install root and the version directories belong to root and are not
# group-writable, so nobody can overwrite a release or repoint `current` by
# accident. Only deps/snpEff is group-writable (below).

install -d -o root -g "$GROUP" -m 0755 "$PREFIX" "$PREFIX/deps"
chmod 0755 "$PREFIX" "$PREFIX/deps"     # earlier layouts made these 2775

# The pre-versioning layout kept the binary at $PREFIX/bin/genome-whisperer.
if [[ -d "$PREFIX/bin" && ! -x "$PREFIX/bin/genome-whisperer" ]]; then
    rmdir "$PREFIX/bin" 2>/dev/null && echo "  removed the empty $PREFIX/bin left by the old layout" || true
elif [[ -x "$PREFIX/bin/genome-whisperer" ]]; then
    warn "$PREFIX/bin/genome-whisperer is from the old single-binary layout and is no longer used; remove $PREFIX/bin when nothing runs it"
fi

# ------------------------------------------------------------ the binary --

if [[ $SKIP_BUILD -eq 0 ]]; then
    log "Building genome-whisperer $VER as $BUILD_USER"
    GO_BIN="$(sudo -u "$BUILD_USER" -i bash -c 'command -v go' 2>/dev/null || true)"
    [[ -n "$GO_BIN" ]] || GO_BIN="/usr/local/go/bin/go"
    [[ -x "$GO_BIN" ]] || die "go not found; install Go 1.27.4+ or use --skip-build"
    BUILD_OUT="$(sudo -u "$BUILD_USER" mktemp -d)"
    sudo -u "$BUILD_USER" -H bash -c "cd '$REPO_DIR' && '$GO_BIN' build -o '$BUILD_OUT/genome-whisperer' ."
    SRC_BIN="$BUILD_OUT/genome-whisperer"
else
    SRC_BIN="$REPO_DIR/genome-whisperer"
    [[ -f "$SRC_BIN" ]] || die "--skip-build given but $SRC_BIN does not exist"
    warn "--skip-build: installing $SRC_BIN as $VER; make sure it was built from this commit"
fi

log "Installing to $VER_DIR"
[[ -d "$VER_DIR" ]] && echo "  $VER is already installed; replacing its binary"
install -d -o root -g "$GROUP" -m 0755 "$VER_DIR" "$VER_DIR/bin"
# Install under a temporary name and rename, so a run already using this
# version never sees a half-written binary.
install -o root -g "$GROUP" -m 0755 "$SRC_BIN" "$VER_DIR/bin/.genome-whisperer.new"
mv -f "$VER_DIR/bin/.genome-whisperer.new" "$VER_DIR/bin/genome-whisperer"
[[ $SKIP_BUILD -eq 0 ]] && rm -rf "$BUILD_OUT"

if [[ $NO_ACTIVATE -eq 1 ]]; then
    log "Not activating $VER (--no-activate)"
    if [[ -L "$PREFIX/current" ]]; then
        echo "  current stays -> $(readlink "$PREFIX/current")"
    else
        warn "there is no current version yet; run: sudo $0 --activate $VER"
    fi
    echo "  try it with: $VER_DIR/bin/genome-whisperer --help"
else
    log "Activating $VER"
    activate "$VER"
fi

# ------------------------------------------------------------------ snpEff --
#
# genome-whisperer finds snpEff.config by following the snpEff symlink on PATH
# and looking beside the launcher or one directory above it, then writes new
# genomes into that config and <snpEff>/data. So snpEff must be a real install
# reached through a symlink (not a wrapper script), and writable by the group.

SNPEFF_DIR="$PREFIX/deps/snpEff"
if [[ -f "$SNPEFF_DIR/snpEff.config" ]]; then
    log "snpEff already installed at $SNPEFF_DIR (keeping its config and databases)"
else
    log "Installing snpEff to $SNPEFF_DIR"
    tmp="$(mktemp -d)"
    curl -fL --retry 3 -o "$tmp/snpEff.zip" "$SNPEFF_URL" \
        || die "snpEff download failed; set SNPEFF_URL to a working snpEff_latest_core.zip link"
    unzip -q "$tmp/snpEff.zip" -d "$tmp"
    [[ -f "$tmp/snpEff/snpEff.config" ]] || die "unexpected snpEff archive layout"
    mv "$tmp/snpEff" "$SNPEFF_DIR"
    rm -rf "$tmp"
fi
mkdir -p "$SNPEFF_DIR/data"
chgrp -R "$GROUP" "$SNPEFF_DIR"
chmod -R g+rwX "$SNPEFF_DIR"
find "$SNPEFF_DIR" -type d -exec chmod g+s {} +
chmod 0755 "$SNPEFF_DIR/scripts/snpEff"
ln -sfn "$SNPEFF_DIR/scripts/snpEff" "$BIN_LINK_DIR/snpEff"

# -------------------------------------------------------------------- GATK --
#
# GATK 4.6 targets Java 17; the system default java is newer, so the gatk
# command is a small wrapper that puts Java 17 first on PATH.

GATK_DIR="$PREFIX/deps/gatk-$GATK_VERSION"
if [[ -x "$GATK_DIR/gatk" ]]; then
    log "GATK $GATK_VERSION already installed"
else
    log "Installing GATK $GATK_VERSION to $GATK_DIR"
    tmp="$(mktemp -d)"
    curl -fL --retry 3 -o "$tmp/gatk.zip" \
        "https://github.com/broadinstitute/gatk/releases/download/$GATK_VERSION/gatk-$GATK_VERSION.zip"
    unzip -q "$tmp/gatk.zip" -d "$tmp"
    mv "$tmp/gatk-$GATK_VERSION" "$GATK_DIR"
    rm -rf "$tmp"
fi
chgrp -R "$GROUP" "$GATK_DIR"
chmod -R g+rX,o+rX "$GATK_DIR"

[[ -x "$JAVA17_HOME/bin/java" ]] || warn "Java 17 not found at $JAVA17_HOME; gatk will use the default java"
cat > "$BIN_LINK_DIR/gatk" <<EOF
#!/usr/bin/env bash
# Installed by genome-whisperer scripts/install-shared.sh
if [[ -x "$JAVA17_HOME/bin/java" ]]; then
    export JAVA_HOME="$JAVA17_HOME"
    export PATH="$JAVA17_HOME/bin:\$PATH"
fi
exec "$GATK_DIR/gatk" "\$@"
EOF
chmod 0755 "$BIN_LINK_DIR/gatk"

# ----------------------------------------------------------------- GLnexus --

if [[ $WITH_GLNEXUS -eq 1 ]]; then
    GLNEXUS_DIR="$PREFIX/deps/glnexus"
    if [[ -x "$GLNEXUS_DIR/glnexus_cli" ]]; then
        log "glnexus_cli already installed"
    else
        log "Installing glnexus_cli $GLNEXUS_VERSION"
        install -d -o root -g "$GROUP" -m 0755 "$GLNEXUS_DIR"
        curl -fL --retry 3 -o "$GLNEXUS_DIR/glnexus_cli" \
            "https://github.com/dnanexus-rnd/GLnexus/releases/download/v$GLNEXUS_VERSION/glnexus_cli"
        chmod 0755 "$GLNEXUS_DIR/glnexus_cli"
    fi
    ln -sfn "$GLNEXUS_DIR/glnexus_cli" "$BIN_LINK_DIR/glnexus_cli"
fi

# ------------------------------------------------------------------ docker --

if [[ -n "$DOCKER_USERS" ]]; then
    log "Adding users to the docker group"
    IFS=',' read -ra users <<< "$DOCKER_USERS"
    for u in "${users[@]}"; do
        if id "$u" >/dev/null 2>&1; then
            usermod -aG docker "$u" && echo "  added $u"
        else
            warn "no such user: $u"
        fi
    done
fi

# ------------------------------------------------------------- group umask --

if [[ $GROUP_UMASK -eq 1 ]]; then
    log "Setting umask 002 at login for members of $GROUP"
    cat > /etc/profile.d/genome-whisperer-umask.sh <<EOF
# Installed by genome-whisperer scripts/install-shared.sh:
# members of $GROUP create group-writable files so shared outputs stay editable.
if id -nG 2>/dev/null | tr ' ' '\n' | grep -qx '$GROUP'; then
    umask 002
fi
EOF
    chmod 0644 /etc/profile.d/genome-whisperer-umask.sh
fi

# ------------------------------------------------------------------ verify --

log "Checking what is on PATH"
missing=0
for t in genome-whisperer samtools bcftools tabix bgzip bwa bwa-mem2 bowtie2 minimap2 \
         blastp bedtools seqtk gffread megahit java gatk snpEff Rscript; do
    if p="$(command -v "$t")"; then
        printf '  %-18s %s\n' "$t" "$p"
    else
        printf '  %-18s \033[1;31mMISSING\033[0m\n' "$t"; missing=1
    fi
done
[[ $WITH_GLNEXUS -eq 1 ]] && printf '  %-18s %s\n' glnexus_cli "$(command -v glnexus_cli || echo MISSING)"
if [[ -e "$BIN_LINK_DIR/genome-whisperer" ]]; then
    printf '  %-18s %s\n' "(resolves to)" "$(readlink -f "$BIN_LINK_DIR/genome-whisperer")"
fi

gatk --version >/dev/null 2>&1 || { warn "'gatk --version' failed"; missing=1; }
snpEff -version >/dev/null 2>&1 || { warn "'snpEff -version' failed"; missing=1; }
for p in ggplot2 gplots gsalib; do
    Rscript -e "quit(status = !requireNamespace('$p', quietly = TRUE))" >/dev/null 2>&1 \
        || warn "R package $p is missing: CPU BQSR will skip its QC plot"
done

echo
echo "Installed versions:"
list_versions

cat <<EOF

Done. genome-whisperer $VER is installed in $VER_DIR.

Switch or roll back:  sudo $0 --activate <version>
List versions:        $0 --list

For GPU (--gpu) runs: users need docker access (--docker-users), every reference
needs a classic BWA index (genome-whisperer PrepareFastaFile --aligner bwa-mem), and
pulling the image now saves each user's first run a 7.5 GB download:
  sudo docker pull nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1

Not installed by this script (add to $PREFIX/deps and symlink into $BIN_LINK_DIR if needed):
  pbmm2 / pbmarkdup  (PacBio long-read alignment)   MaSuRCA, MAC2.0  (GoPan)

Users added to groups must log out and back in for it to take effect.
EOF
exit $missing
