#!/usr/bin/env python3
"""Transfer gene descriptions from onion/DHW30006 to onion/DH066619 by
reciprocal best BLASTP hits between their standard protein sets, writing

    <genomes>/onion/DH066619/annotation/DH066619_descriptions_from_DHW30006_RBH.txt

a "transcript_id<TAB>description" file (with a header) for
scripts/make-gene-descriptions.py's two_col reader. After it has run, add to
GENOMES in make-gene-descriptions.py

    'onion/DH066619': (['DH066619.t2t.gene.split.gff'],
                       at(two_col, 'DH066619_descriptions_from_DHW30006_RBH.txt')),

and run scripts/make-gene-descriptions.py --write onion/DH066619.

    scripts/lift_descriptions_onion.py                  # 16 threads per BLAST
    scripts/lift_descriptions_onion.py --threads 64
    scripts/lift_descriptions_onion.py --min-identity 95 --min-coverage 90

Method: blastp both ways (DH066619 vs DHW30006 and back), best hit per query
by bitscore; a pair is kept when each protein is the other's best hit and the
alignment has at least --min-identity % identity and covers at least
--min-coverage % of both proteins. The DHW30006 description of the hit (from
onion_DHW30006_gene_descriptions.txt, keyed on its TR.* transcript ID) is
given to the DH066619 transcript. Also written beside the output: a .pairs.tsv
with every kept pair and its identity and coverages.

BLAST results are kept in --workdir, so a rerun (e.g. with other cut-offs)
reuses them; delete the directory to redo the search. Each BLAST is run to a
.part file and renamed when complete, so an interrupted run is redone.

Needs blastp and makeblastdb (BLAST+) on PATH. Python 3 standard library only.
GENOMES_DIR [/data/genomes] sets the root. Run it inside screen/tmux: each
BLAST takes on the order of an hour.
"""
import argparse, datetime, gzip, os, subprocess, sys

ROOT = os.environ.get('GENOMES_DIR', '/data/genomes')
SRC = 'onion/DHW30006'          # has descriptions
DST = 'onion/DH066619'          # gets them
OUT_NAME = 'DH066619_descriptions_from_DHW30006_RBH.txt'
FMT = 'qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore'


def protein_file(genome):
    sp, ver = genome.split('/')
    return os.path.join(ROOT, genome, 'annotation', f'{sp}_{ver}_protein.fasta.gz')


def write_plain_fasta(src, dst):
    """Decompressed copy with bare IDs and no trailing stop, for BLAST."""
    n = 0
    with gzip.open(src, 'rt') as f, open(dst + '.part', 'w') as out:
        for l in f:
            if l.startswith('>'):
                out.write('>' + l[1:].split()[0] + '\n'); n += 1
            else:
                out.write(l.strip().rstrip('*.').replace('.', 'X') + '\n')
    os.replace(dst + '.part', dst)
    return n


def run(cmd):
    print('  $ ' + ' '.join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def blast(query, db, out, threads, evalue):
    if os.path.exists(out):
        print(f'reusing {out}', flush=True)
        return
    started = datetime.datetime.now()
    print(f'blastp {os.path.basename(query)} vs {os.path.basename(db)} ({threads} threads), started {started:%H:%M}', flush=True)
    run(['blastp', '-query', query, '-db', db, '-evalue', str(evalue), '-max_target_seqs', '5', '-max_hsps', '1',
         '-num_threads', str(threads), '-outfmt', '6 ' + FMT, '-out', out + '.part'])
    os.replace(out + '.part', out)
    print(f'  done in {datetime.datetime.now() - started}', flush=True)


def best_hits(path):
    """query -> (subject, pident, qcov %, scov %) of its highest-bitscore hit."""
    best = {}
    with open(path) as f:
        for l in f:
            q, s, pid, _len, qlen, slen, qs, qe, ss, se, _ev, bits = l.rstrip('\n').split('\t')
            bits = float(bits)
            if q in best and best[q][0] >= bits:
                continue
            qcov = 100 * (int(qe) - int(qs) + 1) / int(qlen)
            scov = 100 * (abs(int(se) - int(ss)) + 1) / int(slen)
            best[q] = (bits, s, float(pid), qcov, scov)
    return {q: v[1:] for q, v in best.items()}


def read_descriptions(genome):
    sp, ver = genome.split('/')
    p = os.path.join(ROOT, genome, 'annotation', f'{sp}_{ver}_gene_descriptions.txt')
    d = {}
    with open(p) as f:
        next(f)
        for l in f:
            k, _, v = l.rstrip('\n').partition('\t')
            if v:
                d[k] = v
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--threads', type=int, default=16, help='blastp threads [16]')
    ap.add_argument('--min-identity', type=float, default=90, help='minimum %% identity [90]')
    ap.add_argument('--min-coverage', type=float, default=80, help='minimum %% of each protein aligned [80]')
    ap.add_argument('--evalue', type=float, default=1e-10, help='blastp e-value [1e-10]')
    ap.add_argument('--workdir', default=os.path.join(os.environ.get('TMPDIR') or '/scratch/gw', 'lift-onion-descriptions'),
                    help='BLAST files are kept here [$TMPDIR or /scratch/gw]/lift-onion-descriptions')
    args = ap.parse_args()

    for exe in ('blastp', 'makeblastdb'):
        if subprocess.run(['which', exe], capture_output=True).returncode:
            sys.exit(f'{exe} not found: install BLAST+')
    descs = read_descriptions(SRC)
    os.makedirs(args.workdir, exist_ok=True)

    fa = {}
    for g in (SRC, DST):
        name = g.replace('/', '_')
        fa[g] = os.path.join(args.workdir, name + '.fa')
        if not os.path.exists(fa[g]):
            print(f'{g}: {write_plain_fasta(protein_file(g), fa[g])} proteins', flush=True)
        if not os.path.exists(fa[g] + '.pdb') and not os.path.exists(fa[g] + '.psq'):
            run(['makeblastdb', '-in', fa[g], '-dbtype', 'prot', '-out', fa[g]])

    fwd = os.path.join(args.workdir, 'DH066619_vs_DHW30006.tsv')
    rev = os.path.join(args.workdir, 'DHW30006_vs_DH066619.tsv')
    blast(fa[DST], fa[SRC], fwd, args.threads, args.evalue)
    blast(fa[SRC], fa[DST], rev, args.threads, args.evalue)

    f_best, r_best = best_hits(fwd), best_hits(rev)
    n_dst = sum(1 for l in open(fa[DST]) if l.startswith('>'))
    kept, counts = [], dict(hit=len(f_best), rbh=0, passed=0, described=0)
    for q, (s, pid, qcov, scov) in f_best.items():
        if r_best.get(s, (None,))[0] != q:
            continue
        counts['rbh'] += 1
        if pid < args.min_identity or qcov < args.min_coverage or scov < args.min_coverage:
            continue
        counts['passed'] += 1
        d = descs.get(s)
        if d:
            counts['described'] += 1
            kept.append((q, s, pid, qcov, scov, d))

    ann = os.path.join(ROOT, DST, 'annotation')
    out = os.path.join(ann, OUT_NAME)
    with open(out + '.part', 'w') as f:
        f.write('transcript_id\tdescription\n')
        for q, s, *_r, d in sorted(kept):
            f.write(f'{q}\t{d}\n')
    os.replace(out + '.part', out)
    pairs = out.replace('.txt', '.pairs.tsv')
    with open(pairs + '.part', 'w') as f:
        f.write(f'# {datetime.datetime.now():%Y-%m-%d %H:%M} lift_descriptions_onion.py: reciprocal best blastp hits, '
                f'>= {args.min_identity}% identity, >= {args.min_coverage}% coverage of both, e-value {args.evalue}\n')
        f.write('DH066619_transcript\tDHW30006_transcript\tpident\tDH066619_cov\tDHW30006_cov\tdescription\n')
        for q, s, pid, qcov, scov, d in sorted(kept):
            f.write(f'{q}\t{s}\t{pid:.1f}\t{qcov:.1f}\t{scov:.1f}\t{d}\n')
    os.replace(pairs + '.part', pairs)

    pc = lambda n: f'{n} ({100 * n / n_dst:.1f}%)'
    print(f'\nDH066619 proteins: {n_dst}')
    print(f'  with a DHW30006 hit:        {pc(counts["hit"])}')
    print(f'  reciprocal best hit:        {pc(counts["rbh"])}')
    print(f'  passing cut-offs:           {pc(counts["passed"])}')
    print(f'  given a description:        {pc(counts["described"])}')
    print(f'\nwrote {out}\n      {pairs}')
    print("next: add 'onion/DH066619' to GENOMES in make-gene-descriptions.py (see this script's header), then\n"
          '      scripts/make-gene-descriptions.py --write onion/DH066619')


if __name__ == '__main__':
    main()
