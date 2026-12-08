#!/usr/bin/env bash
#
# install-shared.sh — install genome-whisperer for every user on this server.
#
# Two ways to make it available; both share this layout:
#   /opt/genome-whisperer/<version>/bin/genome-whisperer   one directory per build;
#                                                         <version> is `git describe`
#   /opt/genome-whisperer/deps/snpEff/                     official snpEff, group-writable so any
#                                                         member can build databases (CreateSnpEffDB)
#   /opt/genome-whisperer/deps/gatk-<ver>/                 GATK
#   /opt/genome-whisperer/deps/glnexus/                    glnexus_cli (optional, --with-glnexus)
#
# Link mode (default; step-by-step-gw-installation.md does the same by hand):
#   /opt/genome-whisperer/current -> <version>             the version people run
#   /usr/local/bin/genome-whisperer -> /opt/genome-whisperer/current/bin/genome-whisperer
#   /usr/local/bin/{snpEff,gatk[,glnexus_cli]}              gatk is a wrapper running GATK 4.6 on Java 17
#
# Module mode (--modules; step-by-step-gw-module_install.md does the same by hand):
#   /opt/genome-whisperer/modulefiles/genome-whisperer/<version>   one module per build
#   /opt/genome-whisperer/modulefiles/genome-whisperer/.version    the default version
#   `module load genome-whisperer[/<version>]` puts genome-whisperer, snpEff, gatk and
#   glnexus_cli on PATH straight from /opt. Nothing goes in /usr/local/bin; GATK 4.7
#   runs on the default Java, so there is no wrapper.
#
# Everything else (samtools, bcftools, bwa, R, ...) comes from apt into /usr/bin.
#
# Usage (from the repository root or anywhere):
#   sudo scripts/install-shared.sh [options]
#
# Options:
#   --modules              module mode (see above): install Environment Modules and a
#                          modulefile per version instead of links in /usr/local/bin.
#                          Removes the /usr/local/bin links and `current` this script
#                          made in link mode. --list and --activate detect module mode
#                          on their own.
#   --group NAME           group that owns the install and may write to snpEff   (default: plennegy_research)
#   --gatk-version VER     GATK release to install          (default: 4.6.2.0; 4.7.0.0 with --modules)
#   --with-glnexus         also install glnexus_cli (needed for --merger glnexus)
#   --docker-users U1,U2   add these users to the docker group (DeepVariant / Parabricks).
#                          NOTE: docker group membership is equivalent to root access.
#   --group-umask          make members of --group create files group-writable (umask 002)
#                          at login, so shared outputs stay editable by the team
#   --skip-apt             don't install apt packages or the gsalib R package
#   --skip-build           don't rebuild; install the ./genome-whisperer binary already in the repo
#   --no-activate          install the new version but leave the current/default one as it is
#   --allow-dirty          install even if the checkout has uncommitted changes
#   --activate VERSION     only make an already-installed VERSION the one people get
#                          (`current`, or the module default), then exit
#   --list                 list installed versions and which one is current/default, then exit
#   -h, --help             show this help
#
# Re-running is safe: finished steps are skipped and a version that is already
# installed is replaced in place.
# To update genome-whisperer later:  git pull && sudo scripts/install-shared.sh --skip-apt [--modules]

set -euo pipefail

# ----------------------------------------------------------------- defaults --

GROUP="plennegy_research"
GATK_VERSION=""                 # set after argument parsing: depends on --modules
MODULES=0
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
MODULESPATH_FILE="${GW_MODULESPATH_FILE:-/etc/environment-modules/modulespath}"
MODULES_INIT="${GW_MODULES_INIT:-/etc/profile.d/modules.sh}"   # defines `module`
SNPEFF_URL="${SNPEFF_URL:-https://snpeff.odsp.astrazeneca.com/versions/snpEff_latest_core.zip}"
CRAN_URL="${CRAN_URL:-https://cloud.r-project.org}"
JAVA17_HOME="/usr/lib/jvm/java-17-openjdk-amd64"

APT_PACKAGES=(
    samtools bcftools tabix
    bwa bwa-mem2 bowtie2 minimap2
    ncbi-blast+ bedtools seqtk gffread megahit
    default-jre-headless
    r-base-core r-cran-ggplot2 r-cran-gplots
    python3 curl unzip git
)
APT_LINK_MODE=(openjdk-17-jre-headless)   # GATK 4.6 wrapper
APT_MODULE_MODE=(environment-modules)

# ------------------------------------------------------------------ helpers --

log()  { printf '\n\033[1;34m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33mwarning:\033[0m %s\n' "$*" >&2; }
die()  { printf '\033[1;31merror:\033[0m %s\n' "$*" >&2; exit 1; }

usage() { sed -n '2,/^$/{s/^# \{0,1\}//;p}' "$0"; exit 0; }

# --------------------------------------------------------------------- args --

while [[ $# -gt 0 ]]; do
    case "$1" in
        --modules)       MODULES=1; shift ;;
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

MODDIR="$PREFIX/modulefiles/genome-whisperer"

# --list and --activate work out the mode from what is installed: module mode
# once there are modulefiles and no `current` link.
if [[ $MODULES -eq 0 && -d "$MODDIR" && ! -L "$PREFIX/current" ]]; then
    MODULES=1
fi
[[ -n "$GATK_VERSION" ]] || { [[ $MODULES -eq 1 ]] && GATK_VERSION="4.7.0.0" || GATK_VERSION="4.6.2.0"; }

# The version people get: the `current` link, or the module default.
current_version() {
    if [[ $MODULES -eq 1 ]]; then
        [[ -f "$MODDIR/.version" ]] && sed -n 's/^set ModulesVersion "\(.*\)"$/\1/p' "$MODDIR/.version"
    else
        [[ -L "$PREFIX/current" ]] && readlink "$PREFIX/current"
    fi
    return 0
}

# A version directory is anything under $PREFIX with bin/genome-whisperer in it.
list_versions() {
    local cur label found=0
    cur="$(current_version)"
    [[ $MODULES -eq 1 ]] && label=default || label=current
    for d in "$PREFIX"/*/; do
        d="${d%/}"; v="${d##*/}"
        [[ "$v" == current || "$v" == deps || "$v" == modulefiles ]] && continue
        [[ -x "$d/bin/genome-whisperer" ]] || continue
        found=1
        local note=""
        [[ $MODULES -eq 1 && ! -f "$MODDIR/$v" ]] && note=" (no module)"
        if [[ "$v" == "$cur" ]]; then printf '  * %s (%s)%s\n' "$v" "$label" "$note"; else printf '    %s%s\n' "$v" "$note"; fi
    done
    [[ $found -eq 1 ]] || echo "  (no versions installed under $PREFIX)"
}

# Make a version the one people get.
# Link mode: point $PREFIX/current at it. The link is made under a temporary
# name and renamed over the old one, so `current` never disappears, even for a
# run that starts mid-switch.
# Module mode: make it the module default (written the same way).
activate() {
    local ver="$1"
    [[ -x "$PREFIX/$ver/bin/genome-whisperer" ]] || die "version '$ver' is not installed (see --list)"
    if [[ $MODULES -eq 1 ]]; then
        [[ -f "$MODDIR/$ver" ]] || die "version '$ver' has no module in $MODDIR (install it with --modules)"
        printf '#%%Module1.0\nset ModulesVersion "%s"\n' "$ver" > "$MODDIR/.version.new"
        chmod 0644 "$MODDIR/.version.new"
        mv -f "$MODDIR/.version.new" "$MODDIR/.version"
        echo "  module default -> genome-whisperer/$ver"
    else
        ln -sfn "$ver" "$PREFIX/current.new"
        mv -T "$PREFIX/current.new" "$PREFIX/current"
        ln -sfn "$PREFIX/current/bin/genome-whisperer" "$BIN_LINK_DIR/genome-whisperer"
        echo "  current -> $ver"
    fi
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
[[ "$VER" != current && "$VER" != deps && "$VER" != modulefiles && "$VER" != */* && "$VER" != .* ]] \
    || die "unusable version name '$VER'"
VER_DIR="$PREFIX/$VER"
if [[ $MODULES -eq 1 ]]; then
    echo "Installing genome-whisperer $VER (module mode)"
else
    echo "Installing genome-whisperer $VER"
fi

# ---------------------------------------------------------------------- apt --

if [[ $SKIP_APT -eq 0 ]]; then
    log "Installing apt packages"
    apt-get update
    if [[ $MODULES -eq 1 ]]; then
        DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "${APT_PACKAGES[@]}" "${APT_MODULE_MODE[@]}"
    else
        DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "${APT_PACKAGES[@]}" "${APT_LINK_MODE[@]}"
    fi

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

# Link mode activates here; module mode does it once the modulefiles exist.
if [[ $MODULES -eq 0 ]]; then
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
if [[ $MODULES -eq 0 ]]; then
    # The stock launcher finds snpEff.jar one directory above "$0" without
    # following symlinks, so run through $BIN_LINK_DIR/snpEff it looks for
    # /usr/local/snpEff.jar. Make it resolve its own link first (idempotent).
    # Module mode runs it from scripts/ itself and needs neither.
    sed -i '/^jardir=/{/readlink/!s|dirname "\$0"|dirname "$(readlink -f "$0")"|}' "$SNPEFF_DIR/scripts/snpEff"
    grep -q '^jardir=.*readlink -f' "$SNPEFF_DIR/scripts/snpEff" \
        || warn "could not patch $SNPEFF_DIR/scripts/snpEff to follow its symlink; 'snpEff' on PATH may not find snpEff.jar"
    ln -sfn "$SNPEFF_DIR/scripts/snpEff" "$BIN_LINK_DIR/snpEff"
fi

# -------------------------------------------------------------------- GATK --
#
# Link mode: GATK 4.6 targets Java 17; the system default java is newer, so
# the gatk command is a small wrapper that puts Java 17 first on PATH.
# Module mode: GATK 4.7 runs on the default Java and the module puts its own
# directory on PATH, so there is no wrapper.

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

if [[ $MODULES -eq 0 ]]; then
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
fi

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
    [[ $MODULES -eq 0 ]] && ln -sfn "$GLNEXUS_DIR/glnexus_cli" "$BIN_LINK_DIR/glnexus_cli"
fi

# ----------------------------------------------------------------- modules --

if [[ $MODULES -eq 1 ]]; then
    log "Writing modulefiles to $MODDIR"
    install -d -o root -g "$GROUP" -m 0755 "$PREFIX/modulefiles" "$MODDIR"

    # One modulefile shared by every version; the version is the name of the
    # stub that reads it. Rewritten on every run, so it always names the GATK
    # (and GLnexus) installed now.
    glnexus_line=""
    [[ -x "$PREFIX/deps/glnexus/glnexus_cli" ]] && glnexus_line='prepend-path PATH $root/deps/glnexus'
    cat > "$MODDIR/.common.new" <<EOF
#%Module1.0
# Written by genome-whisperer scripts/install-shared.sh --modules; rewritten on every run.
# Shared by every genome-whisperer version: the version is the modulefile's name.
set version [file tail [module-info name]]
set root    $PREFIX

module-whatis "genome-whisperer \$version (plant genomics pipeline) with snpEff, GATK $GATK_VERSION${glnexus_line:+ and GLnexus}"
conflict genome-whisperer

if {![file isdirectory \$root/\$version/bin]} {
    error "genome-whisperer \$version is not installed in \$root/\$version"
}

${glnexus_line}
prepend-path PATH \$root/deps/gatk-$GATK_VERSION
prepend-path PATH \$root/deps/snpEff/scripts
prepend-path PATH \$root/\$version/bin
setenv GENOME_WHISPERER_VERSION \$version
EOF
    chmod 0644 "$MODDIR/.common.new"
    mv -f "$MODDIR/.common.new" "$MODDIR/.common"

    printf '#%%Module1.0\nsource [file join [file dirname $ModulesCurrentModulefile] .common]\n' > "$MODDIR/$VER"
    chmod 0644 "$MODDIR/$VER"
    echo "  module genome-whisperer/$VER"

    if [[ $NO_ACTIVATE -eq 1 && -f "$MODDIR/.version" ]]; then
        echo "  default stays genome-whisperer/$(current_version) (--no-activate)"
    else
        [[ $NO_ACTIVATE -eq 1 ]] && warn "no default module yet, so $VER becomes the default despite --no-activate"
        activate "$VER"
    fi

    # Every user's `module avail` searches the directories listed here.
    if [[ -f "$MODULESPATH_FILE" ]]; then
        if grep -qxF "$PREFIX/modulefiles" "$MODULESPATH_FILE"; then
            echo "  $PREFIX/modulefiles is already in $MODULESPATH_FILE"
        else
            echo "$PREFIX/modulefiles" >> "$MODULESPATH_FILE"
            echo "  added $PREFIX/modulefiles to $MODULESPATH_FILE"
        fi
    else
        warn "$MODULESPATH_FILE not found (is environment-modules installed?); users need: module use $PREFIX/modulefiles"
    fi

    # Leftovers of link mode: only what this script made there, i.e. links
    # into $PREFIX and its own gatk wrapper. Anything else is left alone.
    for t in genome-whisperer snpEff glnexus_cli gatk; do
        f="$BIN_LINK_DIR/$t"
        ours=0
        if [[ -L "$f" ]]; then
            [[ "$(readlink "$f")" == "$PREFIX"/* ]] && ours=1
        elif [[ -f "$f" ]] && grep -q 'Installed by genome-whisperer scripts/install-shared.sh' "$f" 2>/dev/null; then
            ours=1
        fi
        if [[ $ours -eq 1 ]]; then
            rm -f "$f" && echo "  removed link-mode $f"
        fi
    done
    if [[ -L "$PREFIX/current" ]]; then
        rm -f "$PREFIX/current" && echo "  removed link-mode $PREFIX/current (the module default replaces it)"
    fi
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

missing=0
if [[ $MODULES -eq 1 ]]; then
    # Check through a real `module load` in a fresh shell, as a user would.
    log "Checking: module load genome-whisperer/$VER"
    if [[ -f "$MODULES_INIT" ]]; then
        CHECK_PATH="$(bash -c "source '$MODULES_INIT' >/dev/null 2>&1; module use '$PREFIX/modulefiles' && module load 'genome-whisperer/$VER' && printf '%s' \"\$PATH\"" 2>&1)" \
            || { warn "module load genome-whisperer/$VER failed: $CHECK_PATH"; missing=1; CHECK_PATH=""; }
    else
        warn "$MODULES_INIT not found (is environment-modules installed?); checking the module's PATH directly"
        CHECK_PATH=""
    fi
    if [[ -z "$CHECK_PATH" ]]; then
        CHECK_PATH="$VER_DIR/bin:$SNPEFF_DIR/scripts:$GATK_DIR:$PREFIX/deps/glnexus:$PATH"
    fi
    export PATH="$CHECK_PATH"
fi

log "Checking what is on PATH"
for t in genome-whisperer samtools bcftools tabix bgzip bwa bwa-mem2 bowtie2 minimap2 \
         blastp bedtools seqtk gffread megahit java gatk snpEff Rscript; do
    if p="$(command -v "$t")"; then
        printf '  %-18s %s\n' "$t" "$p"
    else
        printf '  %-18s \033[1;31mMISSING\033[0m\n' "$t"; missing=1
    fi
done
[[ $WITH_GLNEXUS -eq 1 ]] && printf '  %-18s %s\n' glnexus_cli "$(command -v glnexus_cli || echo MISSING)"
if [[ $MODULES -eq 0 && -e "$BIN_LINK_DIR/genome-whisperer" ]]; then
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

if [[ $MODULES -eq 1 ]]; then
    cat <<EOF

Done. genome-whisperer $VER is installed in $VER_DIR, as module genome-whisperer/$VER.

Use it (new login shells see the module; in this shell run 'module use $PREFIX/modulefiles' first):
  module avail genome-whisperer
  module load genome-whisperer            # the default; or genome-whisperer/<version>
In scripts and batch jobs:
  source $MODULES_INIT && module load genome-whisperer/$VER

Change the default or roll back:  sudo $0 --activate <version>
List versions:                    $0 --list
EOF
else
    cat <<EOF

Done. genome-whisperer $VER is installed in $VER_DIR.

Switch or roll back:  sudo $0 --activate <version>
List versions:        $0 --list
EOF
fi

cat <<EOF

For GPU (--gpu) runs: users need docker access (--docker-users), every reference
needs a classic BWA index (genome-whisperer PrepareFastaFile --aligner bwa-mem), and
pulling the image now saves each user's first run a 7.5 GB download:
  sudo docker pull nvcr.io/nvidia/clara/clara-parabricks:4.8.0-1

Not installed by this script (add to $PREFIX/deps, then link into $BIN_LINK_DIR or add to the module):
  pbmm2 / pbmarkdup  (PacBio long-read alignment)   MaSuRCA, MAC2.0  (GoPan)

Users added to groups must log out and back in for it to take effect.
EOF
exit $missing
