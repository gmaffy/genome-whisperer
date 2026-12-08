#!/usr/bin/env bash
# Install genome-whisperer for every user as an Environment Module, following
# step-by-step-gw-module_install.md. Safe to re-run: each step is skipped when
# its result is already there, so a re-run after `git pull` just installs the
# new version and its module.
#
#   sudo scripts/install-modules.sh                 # full install / add this version
#   sudo scripts/install-modules.sh --skip-apt      # later versions: skip apt and R
#
# Options:
#   --skip-apt      don't install apt packages or the gsalib R package
#   --glnexus       also install GLnexus (only for --merger glnexus)
#   --umask         make group members' new files group-writable at login
#   --no-default    install this version's module without making it the default
#   --allow-dirty   install from a checkout with uncommitted changes
#
# Settings (environment variables, defaults in brackets):
#   GW_PREFIX [/opt/genome-whisperer]  GW_GROUP [plennegy_research]
#   GATK_VERSION [4.7.0.0]  BWAMEM2_VERSION [2.2.1]  PBMM2_VERSION [26.2.0]
#   GLNEXUS_VERSION [1.4.1]
#   GO [/usr/local/go/bin/go]
set -euo pipefail

PREFIX=${GW_PREFIX:-/opt/genome-whisperer}
GROUP=${GW_GROUP:-plennegy_research}
GATK_VERSION=${GATK_VERSION:-4.7.0.0}
BWAMEM2_VERSION=${BWAMEM2_VERSION:-2.2.1}
PBMM2_VERSION=${PBMM2_VERSION:-26.2.0}
GLNEXUS_VERSION=${GLNEXUS_VERSION:-1.4.1}
GO=${GO:-/usr/local/go/bin/go}
MODULESPATH_FILE=${GW_MODULESPATH_FILE:-/etc/environment-modules/modulespath}
MODULES_INIT=${GW_MODULES_INIT:-/etc/profile.d/modules.sh}
BIN_LINK_DIR=${GW_BIN_LINK_DIR:-/usr/local/bin}
SNPEFF_URL=https://snpeff.odsp.astrazeneca.com/versions/snpEff_latest_core.zip

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
DEPS=$PREFIX/deps
MODDIR=$PREFIX/modulefiles/genome-whisperer
GATK_DIR=$DEPS/gatk-$GATK_VERSION
BWAMEM2_DIR=$DEPS/bwa-mem2-${BWAMEM2_VERSION}_x64-linux
PBMM2_DIR=$DEPS/pbmm2

SKIP_APT=0 GLNEXUS=0 UMASK=0 SET_DEFAULT=1 ALLOW_DIRTY=0
for arg in "$@"; do
    case $arg in
        --skip-apt)    SKIP_APT=1 ;;
        --glnexus)     GLNEXUS=1 ;;
        --umask)       UMASK=1 ;;
        --no-default)  SET_DEFAULT=0 ;;
        --allow-dirty) ALLOW_DIRTY=1 ;;
        -h|--help)     sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        *) echo "unknown option: $arg (see --help)" >&2; exit 2 ;;
    esac
done

step() { printf '\n==> %s\n' "$*"; }
skip() { printf '    already there: %s\n' "$*"; }
die()  { printf 'error: %s\n' "$*" >&2; exit 1; }

[[ $EUID -eq 0 ]] || die "run with sudo"
BUILD_USER=${SUDO_USER:-root}
getent group "$GROUP" >/dev/null || die "group $GROUP does not exist (sudo groupadd $GROUP)"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# Unpacks a downloaded tool into deps/ as root:GROUP, readable by all, writable
# by root only.
install_dep() { # <unpacked dir> <target dir>
    chown -R root:"$GROUP" "$1"
    chmod -R u+rwX,go+rX,go-w "$1"
    mv "$1" "$2"
}

# --------------------------------------------------------------- 1-2. apt, R
if (( SKIP_APT )); then
    step "1-2. System packages and R: skipped (--skip-apt)"
else
    step "1. System packages"
    # bwa-mem2 is not taken from apt: the upstream release goes in deps/ (step 6b).
    apt-get update -q
    DEBIAN_FRONTEND=noninteractive apt-get install -y -q --no-install-recommends \
        environment-modules \
        samtools bcftools tabix \
        bwa bowtie2 minimap2 \
        ncbi-blast+ bedtools seqtk gffread megahit \
        default-jre-headless \
        r-base-core r-cran-ggplot2 r-cran-gplots \
        python3 curl unzip bzip2 git

    step "2. R package gsalib (BQSR plots)"
    if Rscript -e 'quit(status = !requireNamespace("gsalib", quietly = TRUE))' 2>/dev/null; then
        skip gsalib
    else
        Rscript -e 'install.packages("gsalib", repos = "https://cloud.r-project.org")'
    fi
fi

# ----------------------------------------------------------- 3. directories
step "3. Install directories"
install -d -o root -g "$GROUP" -m 0755 "$PREFIX" "$DEPS" "$PREFIX/modulefiles" "$MODDIR"

# ------------------------------------------------------ 4. genome-whisperer
step "4. Build and install genome-whisperer"
[[ -x $GO ]] || die "Go not found at $GO (set GO=/path/to/go)"
as_user() { sudo -u "$BUILD_USER" -H "$@"; }
as_user git -C "$REPO" fetch --tags -q 2>/dev/null || echo "    (git fetch --tags failed; using local tags)"
VER=$(as_user git -C "$REPO" describe --tags --always --dirty)
if [[ $VER == *-dirty ]] && (( ! ALLOW_DIRTY )); then
    as_user git -C "$REPO" status --short
    die "the checkout has uncommitted changes ($VER): commit them, or pass --allow-dirty"
fi
echo "    version: $VER"
chown "$BUILD_USER" "$TMP"
as_user bash -c "cd '$REPO' && '$GO' build -o '$TMP/genome-whisperer' ."
install -d -o root -g "$GROUP" -m 0755 "$PREFIX/$VER" "$PREFIX/$VER/bin"
install -o root -g "$GROUP" -m 0755 "$TMP/genome-whisperer" "$PREFIX/$VER/bin/genome-whisperer.new"
mv -f "$PREFIX/$VER/bin/genome-whisperer.new" "$PREFIX/$VER/bin/genome-whisperer"
echo "    installed $PREFIX/$VER/bin/genome-whisperer"

# --------------------------------------------------------------- 5. snpEff
step "5. snpEff"
if [[ -x $DEPS/snpEff/scripts/snpEff ]]; then
    skip "$DEPS/snpEff"
else
    curl -fsSL -o "$TMP/snpEff.zip" "$SNPEFF_URL" \
        || die "snpEff download failed; the URL may have moved: put snpEff_latest_core.zip's snpEff/ in $DEPS/snpEff and re-run"
    unzip -q "$TMP/snpEff.zip" -d "$TMP"
    mkdir -p "$TMP/snpEff/data"
    mv "$TMP/snpEff" "$DEPS/snpEff"
    # The group can write here, so members can build snpEff databases.
    chgrp -R "$GROUP" "$DEPS/snpEff"
    chmod -R g+rwX,o+rX "$DEPS/snpEff"
    find "$DEPS/snpEff" -type d -exec chmod g+s {} +
    chmod 0755 "$DEPS/snpEff/scripts/snpEff"
    echo "    installed $DEPS/snpEff"
fi

# ----------------------------------------------------------------- 6. GATK
step "6. GATK $GATK_VERSION"
if [[ -x $GATK_DIR/gatk ]]; then
    skip "$GATK_DIR"
else
    curl -fsSL -o "$TMP/gatk.zip" \
        "https://github.com/broadinstitute/gatk/releases/download/$GATK_VERSION/gatk-$GATK_VERSION.zip"
    unzip -q "$TMP/gatk.zip" -d "$TMP"
    install_dep "$TMP/gatk-$GATK_VERSION" "$GATK_DIR"
    echo "    installed $GATK_DIR"
fi

# -------------------------------------------------------------- 6b. bwa-mem2
step "6b. bwa-mem2 $BWAMEM2_VERSION"
# The upstream release: a small dispatcher, bwa-mem2, that runs the build for
# the CPU (bwa-mem2.avx512bw, .avx2, ...) from its own directory.
if [[ -x $BWAMEM2_DIR/bwa-mem2 ]]; then
    skip "$BWAMEM2_DIR"
else
    curl -fsSL -o "$TMP/bwa-mem2.tar.bz2" \
        "https://github.com/bwa-mem2/bwa-mem2/releases/download/v$BWAMEM2_VERSION/bwa-mem2-${BWAMEM2_VERSION}_x64-linux.tar.bz2"
    tar -xjf "$TMP/bwa-mem2.tar.bz2" -C "$TMP"
    install_dep "$TMP/bwa-mem2-${BWAMEM2_VERSION}_x64-linux" "$BWAMEM2_DIR"
    echo "    installed $BWAMEM2_DIR"
fi

# ----------------------------------------------------------------- 6c. pbmm2
step "6c. pbmm2 $PBMM2_VERSION"
# PacBio's single-binary release, for long-read alignment (--aligner pbmm2).
# Kept in an unversioned deps/pbmm2/: to upgrade, delete it and re-run with
# PBMM2_VERSION set.
if [[ -x $PBMM2_DIR/pbmm2 ]]; then
    skip "$PBMM2_DIR ($("$PBMM2_DIR/pbmm2" --version 2>/dev/null | head -1))"
else
    curl -fsSL -o "$TMP/pbmm2" \
        "https://github.com/PacificBiosciences/pbmm2/releases/download/v$PBMM2_VERSION/pbmm2"
    install -d -o root -g "$GROUP" -m 0755 "$PBMM2_DIR"
    install -o root -g "$GROUP" -m 0755 "$TMP/pbmm2" "$PBMM2_DIR/pbmm2"
    echo "    installed $PBMM2_DIR/pbmm2"
fi

# -------------------------------------------------------------- 7. GLnexus
if (( GLNEXUS )); then
    step "7. GLnexus $GLNEXUS_VERSION"
    if [[ -x $DEPS/glnexus/glnexus_cli ]]; then
        skip "$DEPS/glnexus/glnexus_cli"
    else
        install -d -o root -g "$GROUP" -m 0755 "$DEPS/glnexus"
        curl -fsSL -o "$TMP/glnexus_cli" \
            "https://github.com/dnanexus-rnd/GLnexus/releases/download/v$GLNEXUS_VERSION/glnexus_cli"
        install -o root -g "$GROUP" -m 0755 "$TMP/glnexus_cli" "$DEPS/glnexus/glnexus_cli"
        echo "    installed $DEPS/glnexus/glnexus_cli"
    fi
fi

# ---------------------------------------------------------- 8. modulefiles
step "8. Modulefiles"
if [[ -f $MODDIR/.common ]]; then
    # Never overwritten: it may carry local edits. Just check it puts every
    # installed tool on the PATH.
    skip "$MODDIR/.common (left as it is)"
    for d in "$GATK_DIR" "$BWAMEM2_DIR" "$PBMM2_DIR" "$DEPS/snpEff/scripts" $([[ -d $DEPS/glnexus ]] && echo "$DEPS/glnexus"); do
        rel='$root/'${d#"$PREFIX/"}
        grep -qF -e "$rel" -e "$d" "$MODDIR/.common" \
            || echo "    warning: .common has no 'prepend-path PATH $rel' line; add it by hand"
    done
else
    glnexus_line=""
    [[ -d $DEPS/glnexus ]] && glnexus_line="prepend-path PATH \$root/deps/glnexus"
    cat > "$MODDIR/.common" <<EOF
#%Module1.0
# Shared by every genome-whisperer version: the version is the modulefile's name.
# Written once by scripts/install-modules.sh and never overwritten; edit freely.
set version [file tail [module-info name]]
set root    $PREFIX

module-whatis "genome-whisperer \$version. Genomics toolkit created by Godwin Mafireyi"
conflict genome-whisperer

if {![file isdirectory \$root/\$version/bin]} {
    error "genome-whisperer \$version is not installed in \$root/\$version"
}

$glnexus_line
prepend-path PATH \$root/deps/gatk-$GATK_VERSION
prepend-path PATH \$root/deps/bwa-mem2-${BWAMEM2_VERSION}_x64-linux
prepend-path PATH \$root/deps/pbmm2
prepend-path PATH \$root/deps/snpEff/scripts
prepend-path PATH \$root/\$version/bin
setenv GENOME_WHISPERER_VERSION \$version

# Scratch for temporary files, chosen on each machine: the path in
# /etc/genome-whisperer/tmpdir if set, else /scratch/gw, else /var/tmp
# (the first that exists and is writable). pushenv restores the user's own
# TMPDIR when the module is unloaded. See docs/server-tuning.md.
set tmpCandidates {}
if {[file readable /etc/genome-whisperer/tmpdir]} {
    set fh [open /etc/genome-whisperer/tmpdir]
    lappend tmpCandidates [string trim [read \$fh]]
    close \$fh
}
lappend tmpCandidates /scratch/gw /var/tmp
foreach d \$tmpCandidates {
    if {\$d ne "" && [file isdirectory \$d] && [file writable \$d]} {
        pushenv GENOME_WHISPERER_TMPDIR \$d
        pushenv TMPDIR \$d
        break
    }
}
EOF
    chmod 0644 "$MODDIR/.common"
    echo "    wrote $MODDIR/.common"
fi

printf '#%%Module1.0\nsource [file join [file dirname $ModulesCurrentModulefile] .common]\n' > "$MODDIR/$VER"
chmod 0644 "$MODDIR/$VER"
echo "    wrote module genome-whisperer/$VER"

if (( SET_DEFAULT )); then
    printf '#%%Module1.0\nset ModulesVersion "%s"\n' "$VER" > "$MODDIR/.version.new"
    chmod 0644 "$MODDIR/.version.new"
    mv -f "$MODDIR/.version.new" "$MODDIR/.version"
    echo "    default: genome-whisperer/$VER"
else
    echo "    default unchanged: $(sed -n 's/^set ModulesVersion "\(.*\)"/\1/p' "$MODDIR/.version" 2>/dev/null || echo none) (--no-default)"
fi

# ------------------------------------------- 8b. scratch for temporary files
# The modulefile uses /scratch/gw when it exists (see docs/server-tuning.md);
# create it on machines that have a /scratch disk.
if [[ -d /scratch && ! -d /scratch/gw ]]; then
    install -d -m 1777 /scratch/gw
    echo "    created /scratch/gw for temporary files"
fi

# ------------------------------------------- 9. module path for everyone
step "9. Module search path"
if grep -qx "$PREFIX/modulefiles" "$MODULESPATH_FILE" 2>/dev/null; then
    skip "$PREFIX/modulefiles in $MODULESPATH_FILE"
else
    echo "$PREFIX/modulefiles" >> "$MODULESPATH_FILE"
    echo "    added $PREFIX/modulefiles to $MODULESPATH_FILE"
fi

# ------------------------------------------------------------- 11. umask
if (( UMASK )); then
    step "11. Group-writable files for $GROUP members"
    cat > /etc/profile.d/genome-whisperer-umask.sh <<EOF
if id -nG 2>/dev/null | tr ' ' '\n' | grep -qx '$GROUP'; then
    umask 002
fi
EOF
    chmod 0644 /etc/profile.d/genome-whisperer-umask.sh
    echo "    wrote /etc/profile.d/genome-whisperer-umask.sh"
fi

# ------------------------------------- migrating from the /usr/local/bin setup
# Links the link-mode install left would shadow or confuse the module: remove
# the ones that point into $PREFIX, and the `current` link the module replaces.
step "Leftovers from the $BIN_LINK_DIR setup"
removed=0
for l in "$BIN_LINK_DIR"/{genome-whisperer,snpEff,gatk,glnexus_cli,bwa-mem2,pbmm2}; do
    if [[ -L $l && $(readlink "$l") == "$PREFIX"/* ]]; then
        rm -f "$l"; echo "    removed $l"; removed=1
    fi
done
if [[ -L $PREFIX/current ]]; then rm -f "$PREFIX/current"; echo "    removed $PREFIX/current"; removed=1; fi
(( removed )) || echo "    none"

# ----------------------------------------------------------------- 12. check
step "12. Check"
for d in "$GATK_DIR" "$BWAMEM2_DIR" "$PBMM2_DIR"; do
    [[ -n $(find "$d" -maxdepth 1 \( ! -user root -o -perm -o+w \) -print -quit) ]] \
        && echo "    note: $d is writable by someone other than root (sudo chown -R root:$GROUP $d && sudo chmod -R go-w $d)"
done
[[ -f $MODULES_INIT ]] || die "$MODULES_INIT missing: is environment-modules installed?"
as_user bash -c "
    source '$MODULES_INIT'
    module use '$PREFIX/modulefiles'
    module load genome-whisperer/$VER || exit 1
    rc=0
    for t in genome-whisperer snpEff gatk bwa-mem2 pbmm2 samtools bwa java; do
        p=\$(command -v \$t) || { p=MISSING; rc=1; }
        printf '    %-17s %s\n' \$t \"\$p\"
    done
    printf '    %-17s %s\n' version \"\$(genome-whisperer --version 2>&1 | tail -1)\"
    printf '    %-17s %s\n' bwa-mem2 \"\$(bwa-mem2 version 2>&1 | tail -1)\"
    printf '    %-17s %s\n' pbmm2 \"\$(pbmm2 --version 2>&1 | head -1)\"
    exit \$rc
" || die "the module does not provide every tool (see above)"

cat <<EOF

Done: genome-whisperer $VER is installed as module genome-whisperer/$VER.
In a new login shell:   module load genome-whisperer
Add users with:         sudo usermod -aG $GROUP <username>
EOF
