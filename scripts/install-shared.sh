#!/usr/bin/env bash
#
# install-shared.sh — install one genome-whisperer for every user on this server.
#
# Layout:
#   /opt/genome-whisperer/bin/genome-whisperer   the binary (built from this checkout)
#   /opt/genome-whisperer/deps/snpEff/            official snpEff, group-writable so any
#                                                 member can build databases (CreateSnpEffDB)
#   /opt/genome-whisperer/deps/gatk-<ver>/        GATK, run on Java 17 via a wrapper
#   /opt/genome-whisperer/deps/glnexus/           glnexus_cli (optional, --with-glnexus)
#   /usr/local/bin/{genome-whisperer,snpEff,gatk[,glnexus_cli]}
#
# Everything else (samtools, bcftools, bwa, ...) comes from apt into /usr/bin.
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
#   --skip-apt             don't install apt packages
#   --skip-build           don't rebuild the binary; install ./genome-whisperer as is
#   -h, --help             show this help
#
# Re-running is safe: finished steps are skipped and the binary is replaced.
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

PREFIX="/opt/genome-whisperer"
BIN_LINK_DIR="/usr/local/bin"
SNPEFF_URL="${SNPEFF_URL:-https://snpeff.odsp.astrazeneca.com/versions/snpEff_latest_core.zip}"
JAVA17_HOME="/usr/lib/jvm/java-17-openjdk-amd64"

APT_PACKAGES=(
    samtools bcftools tabix
    bwa bwa-mem2 bowtie2 minimap2
    ncbi-blast+ bedtools seqtk gffread megahit
    default-jre-headless openjdk-17-jre-headless
    python3 curl unzip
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
        -h|--help)       usage ;;
        *)               die "unknown option: $1 (see --help)" ;;
    esac
done

[[ $EUID -eq 0 ]] || die "run with sudo: sudo $0 $*"
getent group "$GROUP" >/dev/null || die "group '$GROUP' does not exist"

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
[[ -f "$REPO_DIR/go.mod" ]] || die "can't find the repository root (looked in $REPO_DIR)"

BUILD_USER="${SUDO_USER:-root}"

# Make a directory owned by root:$GROUP, group-writable, setgid so new files
# inherit the group.
shared_dir() {
    install -d -o root -g "$GROUP" -m 2775 "$@"
}

# ---------------------------------------------------------------------- apt --

if [[ $SKIP_APT -eq 0 ]]; then
    log "Installing apt packages"
    apt-get update
    DEBIAN_FRONTEND=noninteractive apt-get install -y "${APT_PACKAGES[@]}"
fi

for t in curl unzip python3; do
    command -v "$t" >/dev/null || die "$t is required (drop --skip-apt or install it)"
done

shared_dir "$PREFIX" "$PREFIX/bin" "$PREFIX/deps"

# ------------------------------------------------------------ the binary --

if [[ $SKIP_BUILD -eq 0 ]]; then
    log "Building genome-whisperer as $BUILD_USER"
    GO_BIN="$(sudo -u "$BUILD_USER" -i bash -c 'command -v go' 2>/dev/null || true)"
    [[ -n "$GO_BIN" ]] || GO_BIN="/usr/local/go/bin/go"
    [[ -x "$GO_BIN" ]] || die "go not found; install Go 1.26+ or use --skip-build"
    BUILD_OUT="$(sudo -u "$BUILD_USER" mktemp -d)"
    sudo -u "$BUILD_USER" -H bash -c "cd '$REPO_DIR' && '$GO_BIN' build -o '$BUILD_OUT/genome-whisperer' ."
    SRC_BIN="$BUILD_OUT/genome-whisperer"
else
    SRC_BIN="$REPO_DIR/genome-whisperer"
    [[ -f "$SRC_BIN" ]] || die "--skip-build given but $SRC_BIN does not exist"
fi

log "Installing binary to $PREFIX/bin"
install -o root -g "$GROUP" -m 0755 "$SRC_BIN" "$PREFIX/bin/genome-whisperer"
ln -sfn "$PREFIX/bin/genome-whisperer" "$BIN_LINK_DIR/genome-whisperer"
[[ $SKIP_BUILD -eq 0 ]] && rm -rf "$BUILD_OUT"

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
         blastp bedtools seqtk gffread megahit java gatk snpEff; do
    if p="$(command -v "$t")"; then
        printf '  %-18s %s\n' "$t" "$p"
    else
        printf '  %-18s \033[1;31mMISSING\033[0m\n' "$t"; missing=1
    fi
done
[[ $WITH_GLNEXUS -eq 1 ]] && printf '  %-18s %s\n' glnexus_cli "$(command -v glnexus_cli || echo MISSING)"

gatk --version >/dev/null 2>&1 || { warn "'gatk --version' failed"; missing=1; }
snpEff -version >/dev/null 2>&1 || { warn "'snpEff -version' failed"; missing=1; }

cat <<EOF

Done. genome-whisperer is installed at $PREFIX and linked into $BIN_LINK_DIR.

Not installed by this script (add to $PREFIX/deps and symlink into $BIN_LINK_DIR if needed):
  pbmm2 / pbmarkdup  (PacBio long-read alignment)   MaSuRCA, MAC2.0  (GoPan)

Users added to groups must log out and back in for it to take effect.
EOF
exit $missing
