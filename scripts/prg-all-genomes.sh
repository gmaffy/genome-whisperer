#!/usr/bin/env bash
# Run genome-whisperer GetProtPrgTopHits for every genome in /data/genomes that
# has a protein FASTA but no PRG file, writing
#   <species>/<version>/annotation/<SPECIES><VERSION>_PRG_TOP_HITS.txt
#
#   scripts/prg-all-genomes.sh --dry-run
#   scripts/prg-all-genomes.sh
#
# PRG_DB is the prefix of the PRGdb protein BLAST database, by default
# ~/tools/prgdb/AllResistanceGenes.fasta (built from AllResistanceGenes.fasta.gz
# downloaded from PRGdb). If the database isn't there but the FASTA, plain or
# .gz, is, the database is built beside it first.
#
# The PRG file is only useful if its protein IDs match the transcript IDs the
# snpEff database (built from the GFF) uses, since AddPrg joins on them. Each
# genome below names the protein FASTA to use and, where its IDs differ from
# the GFF's mRNA IDs, a rule that rewrites them first:
#   -       IDs already match (first word of the FASTA header)
#   idattr  Phytozome: use the header's ID=... value  (Phvul.1 -> Phvul.1.v1.0)
#   oriid   GWH: use the header's OriID=... value     (GWHP... -> Cmos01G0000100.1)
#   p2t     MaizeGDB: protein _P00n -> transcript _T00n
#   ncbi    NCBI: protein accession -> parent mRNA ID from the GFF's CDS lines
# Every rule was checked to match 100% of the proteins to GFF mRNA IDs.
#
# Genomes that already have the output are skipped (FORCE=1 redoes them).
#
# Settings (environment variables, defaults in brackets):
#   PRG_DB [~/tools/prgdb/AllResistanceGenes.fasta]
#   GENOMES_DIR [/data/genomes]   JOBS [8]   THREADS [16]
#   EVALUE [1e-9]       LOG_DIR [~/prg-logs/<date-time>]   FORCE [0]
#   ONLY [all]          space-separated <species>/<version> to limit the run to
set -uo pipefail

GENOMES_DIR=${GENOMES_DIR:-/data/genomes}
PRG_DB=${PRG_DB:-$HOME/tools/prgdb/AllResistanceGenes.fasta}
JOBS=${JOBS:-8}
THREADS=${THREADS:-16}
EVALUE=${EVALUE:-1e-9}
FORCE=${FORCE:-0}
ONLY=${ONLY:-}
LOG_DIR=${LOG_DIR:-$HOME/prg-logs/$(date +%Y%m%d-%H%M%S)}
DRY_RUN=0
[[ ${1:-} == --dry-run ]] && DRY_RUN=1
[[ ${1:-} == -h || ${1:-} == --help ]] && { sed -n '2,/^set -uo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0; }

#  <species>/<version>                  protein FASTA (in annotation/)                        rule    GFF (ncbi rule only)
GENOMES=$(cat <<'EOF'
beans/v1.0                              Pvulgaris_218_v1.0.protein.fa.gz                              idattr  -
beans/v2.1                              Pvulgaris_442_v2.1.protein.fa.gz                              idattr  -
cabbage/Boleraceacapitata_446_v1.0      Boleraceacapitata_446_v1.0.protein.fa.gz                      idattr  -
cabbage/Bol_JZS                         Brassica_oleracea_JZS_v2.pep_edited.fa                        -       -
cabbage/Ensemble                        Brassica_oleracea.BOL.pep.all.fa.gz                           -       -
carrot/v3.0                             Dcarotasubsp_sativus_861_v3.0.protein.edited.fa               -       -
melon/v4                                DHL92_pep_v4.fa.gz                                            -       -
moschata/PKUMo                          GWHGICJ00000000.1.Protein.faa.gz                              oriid   -
moschata/PKUMo_T2T                      moschata_PKUMo_T2T_protein.fasta.gz                           -       -
moschata/v1                             Cmoschata_pep_v1.fa                                           -       -
moschata/v2                             Cmoschata_Rifu_v2_pep.fa                                      -       -
onion/DH066619                          proteins.fa                                                   -       -
onion/DHW30006                          onion_DHW30006_protein.fasta.gz                               -       -
pepo/C39                                Cpepo_C39_pep.fa                                              -       -
pepo/v4.1                               Cpepo_pep_v4.1.fa                                             -       -
pepo/Xu_22S29                           GWHHOJH00000000.1.Protein.faa.gz                              oriid   -
pepper/Chitepin_v2.0                    Capsicum.annuum.var.glabriusculum_Chiltepin_v2.0_PEP.fasta.gz -       -
pepper/CM334                            GCA_000512255.2_ASM51225v2_protein.faa.gz                     ncbi    GCA_000512255.2_ASM51225v2_genomic.gff.gz
pepper/Grif_1614                        Grif_1614_pep.fa.gz                                           -       -
pepper/PI_622928                        PI_632928_pep.fa.gz                                           -       -
pepper/Zhangshugang                     Zhangshugang_pep.fa.gz                                        -       -
pepper/Zunlav2                          Capsicum.annuum.L_Zunla-1_v2.0_PEP.fa                         -       -
sweetcorn/Zm-B73-REFERENCE-NAM-5.0      Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.protein.fa               p2t     -
tomato/ITAG5.0                          Slycopersicum_796_ITAG5.0.protein.fa.gz                       idattr  -
tomato/v4.1                             ITAG4.1_proteins.fasta                                        -       -
watermelon/v2.5_97103                   97103_pep_v2.5.fa                                             -       -
EOF
)

die() { echo "error: $*" >&2; exit 1; }

# genome-whisperer and BLAST+ come from the module / apt.
if ! command -v genome-whisperer >/dev/null; then
    source /etc/profile.d/modules.sh 2>/dev/null && module load genome-whisperer
fi
command -v genome-whisperer >/dev/null || die "genome-whisperer not found: module load genome-whisperer"
command -v blastp >/dev/null || die "blastp not found: sudo apt-get install --no-install-recommends ncbi-blast+"

# Scratch for the ID-rewritten protein files: the module's choice if loaded.
WORK_BASE=${GENOME_WHISPERER_TMPDIR:-}
[[ -z $WORK_BASE ]] && for d in /scratch/gw /var/tmp; do [[ -d $d && -w $d ]] && { WORK_BASE=$d; break; }; done

# rewrite_ids <rule> <gff> : FASTA on stdin -> FASTA with GFF-style IDs on stdout
rewrite_ids() {
    case $1 in
        idattr) awk '/^>/ { if (match($0, / ID=[^ \t]+/)) { print ">" substr($0, RSTART+4, RLENGTH-4); next } } { print }' ;;
        oriid)  awk '/^>/ { if (match($0, /OriID=[^ \t]+/)) { print ">" substr($0, RSTART+6, RLENGTH-6); next } } { print }' ;;
        p2t)    sed -E '/^>/ s/^>([^ \t]+)_P([0-9]+)/>\1_T\2/' ;;
        ncbi)   awk -v gff="$2" '
                    BEGIN { cmd = "zcat -f \"" gff "\""
                            while ((cmd | getline l) > 0) {
                                n = split(l, f, "\t")
                                if (n >= 9 && f[3] == "CDS" && match(f[9], /Name=[^;]+/)) {
                                    nm = substr(f[9], RSTART+5, RLENGTH-5)
                                    if (match(f[9], /Parent=[^;]+/)) map[nm] = substr(f[9], RSTART+7, RLENGTH-7)
                                } }
                            close(cmd) }
                    /^>/ { id = substr($0, 2); sub(/[ \t].*/, "", id); if (id in map) { print ">" map[id]; next } }
                    { print }' ;;
        *)      cat ;;
    esac
}

out_name() { # <species/version> -> SPECIESVERSION_PRG_TOP_HITS.txt, as GetProtPrgTopHits names it
    local sp=${1%%/*} ver=${1#*/}
    echo "${sp^^}${ver^^}_PRG_TOP_HITS.txt"
}

# ----------------------------------------------------------------- plan
declare -a todo=()
echo "PRG database: ${PRG_DB:-<not set>} | $JOBS genomes at a time, $THREADS blastp threads each"
while read -r gv prot rule gff; do
    [[ -z $gv || $gv == \#* ]] && continue
    [[ -n $ONLY && " $ONLY " != *" $gv "* ]] && continue
    a=$GENOMES_DIR/$gv/annotation
    out=$a/$(out_name "$gv")
    if [[ ! -f $a/$prot ]]; then
        status="MISSING protein file"
    elif [[ $rule == ncbi && ! -f $a/$gff ]]; then
        status="MISSING GFF $gff"
    elif [[ -s $out && $FORCE != 1 ]]; then
        status="done (exists)"
    else
        status="to do"; todo+=("$gv|$prot|$rule|$gff")
    fi
    printf '  %-36s %-6s %-14s -> %s\n' "$gv" "$rule" "$status" "$(out_name "$gv")"
done <<<"$GENOMES"
echo "${#todo[@]} to do."
(( DRY_RUN )) && exit 0
(( ${#todo[@]} )) || exit 0

# ------------------------------------------------------ PRG BLAST database
has_protdb() { compgen -G "$1.psq" >/dev/null || compgen -G "$1.pal" >/dev/null || compgen -G "$1.00.psq" >/dev/null; }
if ! has_protdb "$PRG_DB"; then
    src=$PRG_DB; [[ -f $src ]] || src=$PRG_DB.gz
    [[ -f $src ]] || die "no protein BLAST database at $PRG_DB, and no $PRG_DB or $PRG_DB.gz to build it from"
    echo "Building the PRG protein BLAST database $PRG_DB from $src ..."
    # makeblastdb reads plain text only, and rejects non-ASCII bytes in titles
    # (PRGdb writes "Fragaria x ananassa" with a Latin-1 multiplication sign).
    ( set -o pipefail
      gzip -cdf "$src" | LC_ALL=C sed '/^>/ s/[\x80-\xff]/x/g' \
        | makeblastdb -in - -dbtype prot -title "$(basename "$PRG_DB")" -out "$PRG_DB" >/dev/null
    ) || die "makeblastdb failed for $src"
fi

mkdir -p "$LOG_DIR"
echo "Logs: $LOG_DIR"

# prg_one <gv|prot|rule|gff> : runs in the background
prg_one() {
    local gv prot rule gff sp ver a log query work start=$SECONDS name
    IFS='|' read -r gv prot rule gff <<<"$1"
    sp=${gv%%/*}; ver=${gv#*/}; a=$GENOMES_DIR/$gv/annotation
    name=$(out_name "$gv"); log=$LOG_DIR/${gv//\//_}.log
    query=$a/$prot; work=""
    if [[ $rule != - ]]; then
        # GetProtPrgTopHits writes its result beside the protein file, so the
        # rewritten copy gets its own directory and the result is moved after.
        work=$(mktemp -d "$WORK_BASE/prg-${sp}-XXXXXX")
        query=$work/${prot%.gz}
        zcat -f "$a/$prot" | rewrite_ids "$rule" "$a/$gff" >"$query" 2>>"$log"
    fi
    genome-whisperer GetProtPrgTopHits --protein "$query" --prg-db "$PRG_DB" \
        --species "$sp" --ref-version "$ver" --evalue "$EVALUE" -t "$THREADS" >>"$log" 2>&1
    local rc=$?
    if (( rc == 0 )) && [[ -n $work ]]; then
        mv -f "$work/$name" "$a/$name" 2>>"$log" || rc=1
    fi
    [[ -n $work ]] && rm -rf "$work"
    local mins=$(( (SECONDS - start) / 60 ))
    if (( rc == 0 )) && [[ -s $a/$name ]]; then
        echo "==> done    $gv in ${mins} min: $(( $(wc -l <"$a/$name") - 1 )) proteins with a hit -> $a/$name"
    else
        echo "==> FAILED  $gv after ${mins} min: see $log"; tail -3 "$log" | sed 's/^/      /'
        return 1
    fi
}

declare -a failed=()
declare -A RUN=()
for t in "${todo[@]}"; do
    while (( ${#RUN[@]} >= JOBS )); do
        wait -n -p pid; rc=$?
        (( rc == 0 )) || failed+=("${RUN[$pid]}")
        unset "RUN[$pid]"
    done
    echo "==> started $(date '+%F %T')  ${t%%|*}"
    prg_one "$t" &
    RUN[$!]=${t%%|*}
done
while (( ${#RUN[@]} )); do
    wait -n -p pid; rc=$?
    (( rc == 0 )) || failed+=("${RUN[$pid]}")
    unset "RUN[$pid]"
done

echo
echo "Summary: $(( ${#todo[@]} - ${#failed[@]} )) done, ${#failed[@]} failed. Logs: $LOG_DIR"
for g in "${failed[@]}"; do echo "  FAILED  $g"; done
(( ${#failed[@]} == 0 ))
