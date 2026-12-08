#!/usr/bin/env bash
# Run genome-whisperer PrepareFastaFile on every reference genome under a
# genomes directory laid out as <species>/<version>/assembly/<genome>.fa.
#
#   scripts/prepare-all-genomes.sh --dry-run     # list genomes, sizes and memory plan
#   scripts/prepare-all-genomes.sh               # prepare them, several at a time
#
# A reference is every FASTA directly in an assembly/ directory (.fa, .fasta,
# .fna, optionally bgzipped). Sub-folders such as og/ and uncompressed/, and
# *.hardmasked.* / *.softmasked.* copies, are left out. Already-prepared genomes
# only get re-checked, which takes seconds, so the script can be re-run at any
# time. A genome that fails doesn't stop the others; see the summary and logs.
#
# Most of the work is single-threaded (bwa index, bwa-mem2 index, makeblastdb),
# so genomes are prepared in parallel: largest first, at most JOBS at a time,
# and a genome starts only when its estimated peak memory fits in MEM_GB next
# to the ones already running. Only bowtie2-build uses THREADS.
#
# Settings (environment variables, defaults in brackets):
#   GENOMES_DIR [/data/genomes]   JOBS [6]   THREADS [16]
#   MEM_GB [85% of RAM]           LOG_DIR [~/prepare-genomes-logs/<date-time>]
#
# Run it as a normal user who can write to the genomes directory, inside
# tmux/screen: the largest genomes take hours.
set -uo pipefail

GENOMES_DIR=${GENOMES_DIR:-/data/genomes}
JOBS=${JOBS:-6}
THREADS=${THREADS:-16}
ram_gb=$(awk '/MemTotal/ {printf "%d", $2/1024/1024}' /proc/meminfo)
MEM_GB=${MEM_GB:-$(( ram_gb * 85 / 100 ))}
LOG_DIR=${LOG_DIR:-$HOME/prepare-genomes-logs/$(date +%Y%m%d-%H%M%S)}
DRY_RUN=0
[[ ${1:-} == --dry-run ]] && DRY_RUN=1
[[ ${1:-} == -h || ${1:-} == --help ]] && { sed -n '2,/^set -uo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0; }

# genome-whisperer, gatk, bwa-mem2 and pbmm2 come from the module.
if ! command -v genome-whisperer >/dev/null; then
    source /etc/profile.d/modules.sh 2>/dev/null && module load genome-whisperer
fi
command -v genome-whisperer >/dev/null || { echo "genome-whisperer not found: module load genome-whisperer" >&2; exit 1; }
ver=$(genome-whisperer --version 2>/dev/null | awk '{print $NF}')
if [[ $(printf '%s\n3.0.1\n' "$ver" | sort -V | head -1) != 3.0.1 ]]; then
    echo "genome-whisperer $ver is too old: 3.0.1 or newer indexes every aligner and checks existing indexes" >&2
    exit 1
fi

# Peak memory per Gbp of genome, measured on this server (tomato, 0.78 Gbp):
# bwa-mem2 index 23.5 GB, bowtie2-build 2.5 GB at 8 threads and 6.2 GB at 32,
# pbmm2 index 6 GB, bwa index 1.5 GB. Rounded up for safety.
MEM_BWAMEM2=25
MEM_PBMM2=7
mem_bowtie2() { awk -v t="$THREADS" 'BEGIN {printf "%.2f", 1.5 + 0.16 * t}'; }
max_bwamem2_gbp=$(( MEM_GB / MEM_BWAMEM2 ))    # bigger genomes skip bwa-mem2

has() { command -v "$1" >/dev/null; }

genome_gbp() { # genome size in Gbp (decimal): from the .fai if there is one
    local f=$1 bytes
    if [[ -s $f.fai ]]; then
        awk '{s += $2} END {printf "%.2f", s/1e9}' "$f.fai"
    else
        bytes=$(stat -c %s "$f"); [[ $f == *.gz ]] && bytes=$(( bytes * 4 ))  # ~4x compression
        awk -v b="$bytes" 'BEGIN {printf "%.2f", b/1e9}'
    fi
}

# est_gb <fasta> <gbp>: peak memory of the index builds still to do. An index
# that is present counts as done; if PrepareFastaFile finds it corrupt it will
# rebuild it beyond this estimate, which MEM_GB's headroom absorbs.
est_gb() {
    local f=$1 n=$2 peak=2 need
    maxf() { awk -v a="$1" -v b="$2" 'BEGIN {print (a > b) ? a : b}'; }
    if ! [[ -s $f.0123 ]] && has bwa-mem2 && awk -v n="$n" -v m="$max_bwamem2_gbp" 'BEGIN {exit !(n <= m)}'; then
        peak=$(maxf "$peak" "$(awk -v n="$n" -v c=$MEM_BWAMEM2 'BEGIN {print n*c}')")
    fi
    if ! [[ -s $f.1.bt2 || -s $f.1.bt2l ]] && has bowtie2-build; then
        peak=$(maxf "$peak" "$(awk -v n="$n" -v c="$(mem_bowtie2)" 'BEGIN {print n*c}')")
    fi
    if ! [[ -s $f.HIFI.mmi || -s $f.mmi ]] && has pbmm2 && [[ $f != *.gz ]]; then
        peak=$(maxf "$peak" "$(awk -v n="$n" -v c=$MEM_PBMM2 'BEGIN {print n*c}')")
    fi
    awk -v p="$peak" 'BEGIN {printf "%d", p + 0.999}'
}

is_bgzf() { [[ $(head -c 4 "$1" | od -An -tx1 | tr -d ' \n') == 1f8b0804 ]]; }

# Genomes, largest first: the longest jobs start first so they don't end up
# running alone at the end.
mapfile -t found < <(
    find "$GENOMES_DIR" -mindepth 4 -maxdepth 4 -type f -path '*/assembly/*' \
        \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' \
           -o -name '*.fa.gz' -o -name '*.fasta.gz' -o -name '*.fna.gz' \) \
        ! -name '*.hardmasked.*' ! -name '*.softmasked.*'
)
(( ${#found[@]} )) || { echo "no genomes found under $GENOMES_DIR/<species>/<version>/assembly/" >&2; exit 1; }
declare -A GBP EST
for g in "${found[@]}"; do GBP[$g]=$(genome_gbp "$g"); EST[$g]=$(est_gb "$g" "${GBP[$g]}"); done
mapfile -t genomes < <(for g in "${found[@]}"; do echo "${GBP[$g]} $g"; done | sort -k1,1gr -k2 | cut -d' ' -f2-)

echo "genome-whisperer $ver | up to $JOBS genomes at a time, $THREADS threads each | memory budget $MEM_GB of $ram_gb GB"
echo "${#genomes[@]} genomes under $GENOMES_DIR (largest first; Gbp, estimated peak GB):"
for g in "${genomes[@]}"; do
    note=""
    awk -v n="${GBP[$g]}" -v m="$max_bwamem2_gbp" 'BEGIN {exit !(n > m)}' && note="  [too big for bwa-mem2: other aligners only]"
    [[ $g == *.gz ]] && ! is_bgzf "$g" && note="  [plain gzip: will be skipped, recompress with bgzip]"
    (( EST[$g] > MEM_GB )) && note="$note  [over the budget: will run alone]"
    printf '  %6s Gbp %4s GB  %s%s\n' "${GBP[$g]}" "${EST[$g]}" "${g#"$GENOMES_DIR"/}" "$note"
done
(( DRY_RUN )) && exit 0

mkdir -p "$LOG_DIR"
echo "Logs: $LOG_DIR"

# prepare_one <fasta>: runs in the background; writes its log and a short
# result block to <log>.result, and exits non-zero on failure.
prepare_one() {
    local g=$1 name=${1#"$GENOMES_DIR"/} log rc=0 start=$SECONDS a t
    log=$LOG_DIR/$(echo "$name" | tr '/' '_').log
    if awk -v n="${GBP[$g]}" -v m="$max_bwamem2_gbp" 'BEGIN {exit !(n > m)}'; then
        # Every aligner but bwa-mem2, one at a time (--aligner X fails when X
        # isn't installed, so only the installed ones are asked for).
        for a in bwa-mem bowtie2 pbmm2; do
            case $a in bwa-mem) t=bwa ;; bowtie2) t=bowtie2-build ;; *) t=$a ;; esac
            has "$t" || continue
            genome-whisperer PrepareFastaFile -r "$g" --aligner "$a" -t "$THREADS" >>"$log" 2>&1 || rc=1
        done
    else
        genome-whisperer PrepareFastaFile -r "$g" -t "$THREADS" >"$log" 2>&1 || rc=1
    fi
    {
        echo "==> $(date '+%F %T')  finished $name in $(( (SECONDS - start) / 60 )) min"
        sed -n '/^Reference preparation for/,/^$/p' "$log" | grep -v '^Reference preparation\|^$' | sed 's/^/  /'
        (( rc == 0 )) || { echo "    FAILED: see $log"; tail -3 "$log" | sed 's/^/      /'; }
    } >"$log.result"
    return $rc
}

declare -A RUN_MEM=() RUN_NAME=() RUN_LOG=()
declare -a ok=() failed=() skipped=()
used=0

collect() { # wait for one running genome to finish and report it
    local pid rc
    wait -n -p pid; rc=$?
    [[ -n ${pid:-} && -n ${RUN_NAME[$pid]:-} ]] || return 0
    cat "${RUN_LOG[$pid]}.result" 2>/dev/null
    if (( rc == 0 )); then ok+=("${RUN_NAME[$pid]}"); else failed+=("${RUN_NAME[$pid]}"); fi
    used=$(( used - RUN_MEM[$pid] ))
    unset "RUN_MEM[$pid]" "RUN_NAME[$pid]" "RUN_LOG[$pid]"
    echo "    running: ${#RUN_NAME[@]}, reserved ${used}/${MEM_GB} GB"
}

for g in "${genomes[@]}"; do
    name=${g#"$GENOMES_DIR"/}
    if [[ $g == *.gz ]] && ! is_bgzf "$g"; then
        echo "==> skipped $name: plain gzip, not bgzip (samtools can't index it)"
        skipped+=("$name"); continue
    fi
    need=${EST[$g]}
    # A genome bigger than the whole budget waits until it can run alone.
    (( need > MEM_GB )) && need=$MEM_GB
    while (( ${#RUN_NAME[@]} >= JOBS || used + need > MEM_GB )); do collect; done

    prepare_one "$g" &
    pid=$!
    RUN_MEM[$pid]=$need; RUN_NAME[$pid]=$name
    RUN_LOG[$pid]=$LOG_DIR/$(echo "$name" | tr '/' '_').log
    used=$(( used + need ))
    echo "==> $(date '+%F %T')  started  $name (${GBP[$g]} Gbp, ~${EST[$g]} GB)  running: ${#RUN_NAME[@]}, reserved ${used}/${MEM_GB} GB"
done
while (( ${#RUN_NAME[@]} )); do collect; done

echo
echo "Summary: ${#ok[@]} prepared, ${#failed[@]} failed, ${#skipped[@]} skipped. Logs: $LOG_DIR"
for n in "${failed[@]}";  do echo "  FAILED   $n"; done
for n in "${skipped[@]}"; do echo "  skipped  $n"; done
(( ${#failed[@]} == 0 ))
