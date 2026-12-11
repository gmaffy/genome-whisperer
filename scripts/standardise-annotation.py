#!/usr/bin/env python3
"""Copy each genome's chosen GFF3, CDS and protein FASTA to standard names,
bgzipped, beside the originals:

    <genomes>/<species>/<version>/annotation/<species>_<version>_genes.gff3.gz
    <genomes>/<species>/<version>/annotation/<species>_<version>_cds.fasta.gz
    <genomes>/<species>/<version>/annotation/<species>_<version>_protein.fasta.gz

    scripts/standardise-annotation.py                  # dry run: what would happen
    scripts/standardise-annotation.py --write          # write files and manifests
    scripts/standardise-annotation.py --write pepper/CM334 tomato/ITAG5.0

Which file is used for each genome is fixed in SELECTION below, chosen by
building every candidate with genome-whisperer CreateSnpEffDB and by checking
it against snpEff's input rules (pcingola.github.io/SnpEff/snpeff/build_db/):
GFF seqids must match the reference, Parent= must match an ID, transcripts need
exon and CDS features, CDS/protein need one record per transcript, and the
CDS/protein check must stay under 2-3 % errors.

A copy is the original content unchanged (verified: the md5 of the
decompressed copy equals the md5 of the decompressed original) unless the
genome lists FIXES, which repair a real error in the source GFF3:
  phase        recompute column 8 of CDS lines from the cumulative CDS length;
               the source wrote frame (length % 3) where GFF3 wants phase
  seqids:dict  rename seqids to the reference's names, mapped by the per-
               sequence MD5 in the original and current .dict files
  seqids:report rename seqids to the reference's names via NCBI's
               assembly_report.txt (GenBank-Accn -> Sequence-Name), checked
               against the reference .fai lengths
  reparent     point exon/CDS lines whose Parent= is a gene at that gene's
               only mRNA (refused if a gene has more than one)
A CDS or protein given as 'gffread' has no source file: it is made with
gffread (-x CDS, -y protein) from the standard GFF3 written just before it
and the reference FASTA in assembly/; gffread's '.' stop codon becomes '*'.
ID differences between the GFF3 and the FASTA records (gene-named records,
transcript:/mRNA:/rna- prefixes, NCBI protein_id) are NOT edited here:
genome-whisperer CreateSnpEffDB reconciles them when it stages the files.

Every genome gets annotation/standard_files.tsv (what was copied from where,
md5s, record counts, fixes) and the root gets STANDARD_FILES.md, a summary
rebuilt from all manifests. Copies are written to a .tmp file, verified,
renamed into place and made read-only. A rerun skips files whose source and
selection are unchanged, and rewrites (reporting STALE) when they changed.

Needs bgzip on PATH. Python 3 standard library only. GENOMES_DIR
[/data/genomes] sets the root.
"""
import datetime, gzip, hashlib, os, re, subprocess, sys

ROOT = os.environ.get('GENOMES_DIR', '/data/genomes')
WRITE = '--write' in sys.argv
if '-h' in sys.argv or '--help' in sys.argv:
    print(__doc__.strip()); sys.exit(0)
ONLY = [a for a in sys.argv[1:] if not a.startswith('-')]
SCRIPT = 'standardise-annotation.py v1'
ROLES = (('gff', 'genes.gff3.gz'), ('cds', 'cds.fasta.gz'), ('protein', 'protein.fasta.gz'))

# genome: gff, cds, protein (file names in annotation/), optional fixes, note.
SELECTION = {
    'beans/v1.0': dict(gff='Pvulgaris_218_v1.0.gene_exons.gff3.gz', cds='Pvulgaris_218_v1.0.cds.fa.gz', protein='Pvulgaris_218_v1.0.protein.fa.gz',
                       note='gene_exons: gene.gff3 has no exons (snpEff transcript errors 2.3% -> 12.1%)'),
    'beans/v2.1': dict(gff='Pvulgaris_442_v2.1.gene_exons.gff3.gz', cds='Pvulgaris_442_v2.1.cds.fa.gz', protein='Pvulgaris_442_v2.1.protein.fa.gz',
                       note='gene_exons: gene.gff3 has no exons (snpEff transcript errors 0.9% -> 11.6%)'),
    'cabbage/Boleraceacapitata_446_v1.0': dict(gff='Boleraceacapitata_446_v1.0.gene_exons.gff3.gz', cds='Boleraceacapitata_446_v1.0.cds.fa.gz',
                       protein='Boleraceacapitata_446_v1.0.protein.fa.gz', note='gene_exons: has exon features'),
    'cabbage/Bol_JZS': dict(gff='Brassica_oleracea_JZS_v2.gene.gff3', cds='Brassica_oleracea_JZS_v2.cds.fa', protein='Brassica_oleracea_JZS_v2.pep.fa',
                       note='original CDS/protein: records are named by gene ID; genome-whisperer maps them to the single .m1 transcript '
                            '(the *_edited.fa files differ only in headers). GFF has no exon features: snpEff derives exons from CDS'),
    'cabbage/Ensemble': dict(gff='Brassica_oleracea.BOL.57.gff3.gz', cds='Brassica_oleracea.BOL.cds.all.fa.gz', protein='Brassica_oleracea.BOL.pep.all.fa.gz',
                       note='Ensembl transcript:/gene: IDs vs transcript_id: genome-whisperer rewrites Parent= when staging'),
    'carrot/v3.0': dict(gff='Dcarotasubsp_sativus_861_v3.0.gene_exons.gff3', cds='Dcarotasubsp_sativus_861_v3.0.cds.fa', protein='Dcarotasubsp_sativus_861_v3.0.protein.fa',
                       note='original CDS/protein (the .edited.fa files only prepend the ID= value to the header)'),
    'maxima/v1.1': dict(gff='Cmaxima_v1.1.gff3', cds='Cmaxima_CDS_v1.1.fa', protein='Cmaxima_pep_v1.1.fa'),
    'maxima/v2': dict(gff='Cmaxima_Rimu_v2.gff3', cds='Cmaxima_Rimu_v2_CDS.fa', protein='Cmaxima_Rimu_v2_pep.fa'),
    'melon/v4': dict(gff='DHL92_v4.gff3.gz', cds='DHL92_CDS_v4.fa.gz', protein='DHL92_pep_v4.fa.gz'),
    'moschata/PKUMo': dict(gff='GWHGICJ00000000.1.gff.gz', cds='GWHGICJ00000000.1.CDS.fasta.gz', protein='GWHGICJ00000000.1.Protein.faa.gz',
                       note='GWH accessions: genome-whisperer maps them to the GFF IDs'),
    'moschata/PKUMo_T2T': dict(gff='PKUMo.gff3', cds='CDS.fasta', protein='Protein.pep',
                       note='PumpkinDB (omicsplant.cn) release used in the paper; not the GWH assembly in moschata/PKUMo'),
    'moschata/v1': dict(gff='Cmoschata_v1.gff3', cds='Cmoschata_CDS_v1.fa', protein='Cmoschata_pep_v1.fa'),
    'moschata/v2': dict(gff='Cmoschata_Rifu_v2.gff3', cds='Cmoschata_Rifu_v2_CDS.fa', protein='Cmoschata_Rifu_v2_pep.fa'),
    'onion/DHW30006': dict(gff='DHW30006.final.gff3', cds='gffread', protein='gffread', fixes=['reparent', 'phase'],
                       note='no CDS/protein FASTA published (figshare 28079846 has genome + GFF only): made with gffread; '
                            'source exon/CDS lines name the gene as Parent and CDS phase is "."'),
    'onion/DH066619': dict(gff='DH066619.t2t.gene.split.gff', cds='cds.fa', protein='proteins.fa'),
    'pepo/C39': dict(gff='Cpepo_C39.gff3', cds='Cpepo_C39_CDS.fa', protein='Cpepo_C39_pep.fa'),
    'pepo/v4.1': dict(gff='Cpepo_v4.1.gff3', cds='Cpepo_CDS_v4.1.fa', protein='Cpepo_pep_v4.1.fa'),
    'pepo/Xu_22S29': dict(gff='GWHHOJH00000000.1.gff.gz', cds='GWHHOJH00000000.1.CDS.fasta.gz', protein='GWHHOJH00000000.1.Protein.faa.gz',
                       note='GWH accessions: genome-whisperer maps them to the GFF IDs'),
    'pepper/Chitepin_v2.0': dict(gff='Capsicum.annuum.var.glabriusculum_Chiltepin_v2.0.genes.gff.gz', cds='Capsicum.annuum.var.glabriusculum_Chiltepin_v2.0_CDS.fasta.gz',
                       protein='Capsicum.annuum.var.glabriusculum_Chiltepin_v2.0_PEP.fasta.gz',
                       note='no exon features; source CDS lack stop codons (snpEff flags 36% of transcripts incomplete)'),
    'pepper/CM334': dict(gff='GCA_000512255.2_ASM51225v2_genomic.gff.gz', cds='GCA_000512255.2_ASM51225v2_cds_from_genomic.fna.gz',
                       protein='GCA_000512255.2_ASM51225v2_protein.faa.gz', fixes=['seqids:report'],
                       report='../assembly/GCA_000512255.2_ASM51225v2_assembly_report.txt',
                       note='GFF uses GenBank accessions, the _corrected reference uses assembly sequence names; NCBI IDs mapped by genome-whisperer'),
    'pepper/Grif_1614': dict(gff='Grif_1614.gff3.gz', cds='Grif_1614_CDS.fa.gz', protein='Grif_1614_pep.fa.gz', fixes=['phase'],
                       note='source CDS phase is frame (76% of transcripts wrong; snpEff CDS check 75.8% errors)'),
    'pepper/PI_622928': dict(gff='PI_632928.gff3.gz', cds='PI_632928_CDS.fa.gz', protein='PI_632928_pep.fa.gz', fixes=['phase'],
                       note='source CDS phase is frame (37% of transcripts wrong; snpEff CDS check 37.0% errors)'),
    'pepper/UCD10Xv1.1': dict(gff='GCF_002878395.1_UCD10Xv1.1_genomic_corrected.gff', cds='GCF_002878395.1_UCD10Xv1.1_cds_from_genomic.fna',
                       protein='GCF_002878395.1_UCD10Xv1.1_protein.faa',
                       note='_corrected matches the _corrected reference (genomic.gff does not; _corrected_og.gff is an identical duplicate); '
                            'NCBI rna-/transcript_id and protein_id mapped by genome-whisperer'),
    'pepper/Zhangshugang': dict(gff='Zhangshugang.gff3.gz', cds='Zhangshugang_CDS.fa.gz', protein='Zhangshugang_pep.fa.gz'),
    'pepper/Zunlav2': dict(gff='Capsicum.annuum.L_Zunla-1_v2.0_genes.gff', cds='Capsicum.annuum.L_Zunla-1_v2.0_CDS.fa', protein='Capsicum.annuum.L_Zunla-1_v2.0_PEP.fa',
                       note='genes.gff: cdna.gff.gz repeats every transcript ID; no exon features'),
    'sweetcorn/Zm-B73-REFERENCE-NAM-5.0': dict(gff='Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3', cds='Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cds.fa',
                       protein='Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.protein.fa',
                       note='full CDS: canonical.cds leaves 32,783 transcripts unchecked'),
    'tomato/ITAG5.0': dict(gff='Slycopersicum_796_ITAG5.0.gene_exons.gff3.gz', cds='Slycopersicum_796_ITAG5.0.cds.fa.gz', protein='Slycopersicum_796_ITAG5.0.protein.fa.gz',
                       fixes=['seqids:dict'], dict_old='../assembly/og/Slycopersicum_796_SL5.0.dict',
                       note='GFF seqids 0-12, the renamed reference SL5.ch00-12'),
    'tomato/v4.1': dict(gff='ITAG4.1_gene_models.gff', cds='ITAG4.1_CDS.fasta', protein='ITAG4.1_proteins.fasta',
                       note='original GFF: mRNA:-prefixed IDs mapped by genome-whisperer (the .edited.gff strips them, changing transcript IDs)'),
    'watermelon/v2.5_97103': dict(gff='97103_v2.5.gff3', cds='97103_CDS_v2.5.fa', protein='97103_pep_v2.5.fa'),
}
NOT_STANDARDISED = {
    'onion/GCA_030765085.1_ASM3076508v1': 'no annotation',
    'beans/BAT93': 'no annotation',
    'maxima/HZAU': 'no annotation',
}


def op(p):
    return gzip.open(p, 'rt', errors='strict') if p.endswith('.gz') else open(p)


def md5_file(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def ref_fai(genome):
    a = os.path.join(ROOT, genome, 'assembly')
    fais = sorted(f for f in os.listdir(a) if f.endswith('.fai') and 'masked' not in f)
    if not fais:
        raise SystemExit(f'{genome}: no .fai in {a}')
    return {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(os.path.join(a, fais[0]))}


def dict_md5s(path):
    out = {}
    for l in open(path):
        if l.startswith('@SQ'):
            f = dict(x.split(':', 1) for x in l.rstrip('\n').split('\t')[1:] if ':' in x)
            out[f['SN']] = (f['M5'], int(f['LN']))
    return out


def seqid_map(genome, sel, kind):
    """Old GFF seqid -> reference name, each pair verified."""
    ann = os.path.join(ROOT, genome, 'annotation')
    fai = ref_fai(genome)
    m = {}
    if kind == 'dict':
        a = os.path.join(ROOT, genome, 'assembly')
        new = dict_md5s(os.path.join(a, [f for f in sorted(os.listdir(a)) if f.endswith('.dict')][0]))
        by_md5 = {v: k for k, v in new.items()}
        for old, v in dict_md5s(os.path.join(ann, sel['dict_old'])).items():
            if v in by_md5:
                m[old] = by_md5[v]
    else:
        for l in open(os.path.join(ann, sel['report'])):
            if l.startswith('#'):
                continue
            c = l.rstrip('\n').split('\t')
            name, accn, length = c[0], c[4], c[8]
            if name in fai:
                if fai[name] != int(length):
                    raise SystemExit(f'{genome}: {accn}->{name} length {length} != reference {fai[name]}')
                m[accn] = name
    return m, fai


def fix_phase(lines):
    """Recompute CDS phase per transcript; return (lines, n_changed)."""
    cds = {}
    for i, l in enumerate(lines):
        c = l.split('\t')
        if len(c) >= 9 and c[2] == 'CDS':
            par = re.search(r'(?:^|;)\s*Parent=([^;]+)', c[8])
            for p in (par.group(1).split(',') if par else []):
                cds.setdefault(p, []).append(i)
    changed = 0
    for idxs in cds.values():
        segs = sorted(idxs, key=lambda i: int(lines[i].split('\t')[3]))
        if lines[segs[0]].split('\t')[6] == '-':
            segs.reverse()
        first = lines[segs[0]].split('\t')[7]
        # a partial gene's first CDS keeps its own phase; later ones follow from it
        cum = -int(first) if first in ('1', '2') else 0
        for i in segs:
            c = lines[i].split('\t')
            want = str((3 - cum % 3) % 3) if i != segs[0] else (c[7] if c[7] in ('0', '1', '2') else '0')
            if c[7] != want:
                c[7] = want
                lines[i] = '\t'.join(c)
                changed += 1
            cum += int(c[4]) - int(c[3]) + 1
    return lines, changed


def fix_reparent(lines):
    """exon/CDS Parent= gene -> the gene's only mRNA; return (lines, n_changed)."""
    tx = {}
    for l in lines:
        c = l.split('\t')
        if len(c) >= 9 and c[2] in ('mRNA', 'transcript'):
            a = dict(kv.split('=', 1) for kv in c[8].strip().strip(';').split(';') if '=' in kv)
            for g in a.get('Parent', '').split(','):
                tx.setdefault(g, []).append(a['ID'])
    multi = [g for g, t in tx.items() if len(t) > 1]
    if multi:
        raise SystemExit(f'reparent: {len(multi)} genes have several mRNAs, e.g. {multi[:3]}')
    changed = 0
    for i, l in enumerate(lines):
        c = l.split('\t')
        if len(c) >= 9 and c[2] in ('exon', 'CDS'):
            new = re.sub(r'(^|;)(\s*Parent=)([^;]+)',
                         lambda m: m.group(1) + m.group(2) + ','.join(tx.get(p, [p])[0] for p in m.group(3).split(',')),
                         c[8])
            if new != c[8]:
                c[8] = new; lines[i] = '\t'.join(c); changed += 1
    return lines, changed


def ref_fasta(genome):
    a = os.path.join(ROOT, genome, 'assembly')
    fas = sorted(f[:-4] for f in os.listdir(a) if f.endswith('.fai') and 'masked' not in f
                 and not f[:-4].endswith('.gz') and os.path.exists(os.path.join(a, f[:-4])))
    if not fas:
        raise SystemExit(f'{genome}: no uncompressed indexed reference FASTA in {a}')
    return os.path.join(a, fas[0])


def gffread_fasta(genome, gff, role):
    """Run gffread on the standard GFF; yield the FASTA text (protein stops '.' -> '*')."""
    ref = ref_fasta(genome)
    flag = '-x' if role == 'cds' else '-y'
    # gffread cannot read gzip: give it the GFF decompressed
    import tempfile
    with tempfile.NamedTemporaryFile('w', suffix='.gff3', dir=os.environ.get('TMPDIR')) as t:
        with op(gff) as f:
            for chunk in iter(lambda: f.read(1 << 22), ''):
                t.write(chunk)
        t.flush()
        r = subprocess.run(['gffread', t.name, '-g', ref, flag, '/dev/stdout'], capture_output=True)
    if r.returncode != 0:
        raise SystemExit(f'{genome}: gffread {flag} failed: {r.stderr[-500:].decode(errors="replace")}')
    if r.stderr.strip():
        print(f'{genome}: gffread {flag}: {r.stderr[-500:].decode(errors="replace")}', file=sys.stderr)
    out = r.stdout.decode()
    if role == 'protein':
        out = '\n'.join(l if l.startswith('>') else l.replace('.', '*') for l in out.split('\n'))
    return out, ref


def transform_gff(genome, sel, src):
    """Return (content, modifications, n_changed) for a GFF needing fixes."""
    lines = op(src).read().split('\n')
    mods, n = [], 0
    for fx in sel.get('fixes', []):
        if fx == 'reparent':
            lines, k = fix_reparent(lines)
            mods.append(f'exon/CDS Parent= moved from gene to its mRNA on {k} lines'); n += k
        elif fx == 'phase':
            lines, k = fix_phase(lines)
            mods.append(f'phase recomputed on {k} CDS lines'); n += k
        elif fx.startswith('seqids:'):
            m, fai = seqid_map(genome, sel, fx.split(':')[1])
            k, missing = 0, set()
            for i, l in enumerate(lines):
                if l.startswith('##sequence-region'):
                    p = l.split()
                    if len(p) > 1 and p[1] in m:
                        p[1] = m[p[1]]; lines[i] = '   '.join(p); k += 1
                    continue
                if not l or l[0] == '#':
                    continue
                c = l.split('\t')
                if c[0] not in m:
                    missing.add(c[0]); continue
                c[0] = m[c[0]]
                if int(c[4]) > fai[c[0]]:
                    raise SystemExit(f'{genome}: feature beyond end of {c[0]}: {l[:120]}')
                lines[i] = '\t'.join(c); k += 1
            if missing:
                raise SystemExit(f'{genome}: {len(missing)} GFF seqids have no reference name, e.g. {sorted(missing)[:3]}')
            mods.append(f'seqids renamed to reference names on {k} lines ({len(set(m.values()))} sequences, via {fx.split(":")[1]})')
            n += k
    return '\n'.join(lines), mods, n


def content_md5_and_records(path, role):
    h, n = hashlib.md5(), 0
    with op(path) as f:
        for l in f:
            h.update(l.encode())
            if role == 'gff':
                c = l.split('\t')
                n += len(c) > 2 and c[2] in ('mRNA', 'transcript')
            else:
                n += l.startswith('>')
    return h.hexdigest(), n


def write_bgzip(text_iter, dst):
    tmp = dst + '.tmp'
    h = hashlib.md5()
    with open(tmp, 'wb') as out:
        p = subprocess.Popen(['bgzip', '-c'], stdin=subprocess.PIPE, stdout=out)
        for chunk in text_iter:
            b = chunk.encode()
            h.update(b)
            p.stdin.write(b)
        p.stdin.close()
        if p.wait() != 0:
            raise SystemExit(f'bgzip failed for {dst}')
    return tmp, h.hexdigest()


def read_manifest(path):
    rows = {}
    if os.path.exists(path):
        lines = open(path).read().splitlines()
        hdr = lines[0].split('\t')
        for l in lines[1:]:
            r = dict(zip(hdr, l.split('\t')))
            rows[r['role']] = r
    return rows


MANIFEST_COLS = ['role', 'standard_file', 'source_file', 'source_md5', 'source_content_md5', 'content_md5',
                 'records', 'modification', 'note', 'created', 'script']


def do_genome(genome, sel):
    sp, ver = genome.split('/', 1)
    ann = os.path.join(ROOT, genome, 'annotation')
    mpath = os.path.join(ann, 'standard_files.tsv')
    old = read_manifest(mpath)
    rows, report = [], []
    for role, suffix in ROLES:
        dst = os.path.join(ann, f'{sp}_{ver}_{suffix}')
        if sel[role] == 'gffread':
            rows_r, rep_r = gffread_role(genome, sel, role, dst, os.path.join(ann, f'{sp}_{ver}_genes.gff3.gz'),
                                         old.get(role))
            rows += rows_r; report += rep_r
            continue
        src = os.path.join(ann, sel[role])
        if not os.path.exists(src):
            raise SystemExit(f'{genome}: {role} source {src} missing')
        src_md5 = md5_file(src)
        fixes = sel.get('fixes', []) if role == 'gff' else []
        prev = old.get(role)
        if prev and os.path.exists(dst) and prev['source_md5'] == src_md5 and prev['source_file'] == sel[role] \
                and prev['script'] == SCRIPT:
            rows.append(prev); report.append((role, 'up to date', os.path.basename(dst), prev['modification']))
            continue
        state = 'STALE -> rewrite' if os.path.exists(dst) else 'create'
        if not WRITE:
            report.append((role, f'would {state}', os.path.basename(dst), ', '.join(fixes) or 'none'))
            continue
        src_cmd5, n = content_md5_and_records(src, role)
        if fixes:
            text, mods, nchg = transform_gff(genome, sel, src)
            tmp, out_md5 = write_bgzip([text], dst)
            mod = '; '.join(mods)
        else:
            tmp, out_md5 = write_bgzip(iter(lambda f=op(src): f.read(1 << 22), ''), dst)
            mod = 'none'
            if out_md5 != src_cmd5:
                os.remove(tmp)
                raise SystemExit(f'{genome}: {role} copy md5 {out_md5} != source {src_cmd5}')
        # verify the bgzipped file decompresses to what was written
        h = hashlib.md5()
        with gzip.open(tmp, 'rb') as f:
            for b in iter(lambda: f.read(1 << 22), b''):
                h.update(b)
        if h.hexdigest() != out_md5:
            os.remove(tmp)
            raise SystemExit(f'{genome}: {role} bgzip round-trip md5 mismatch')
        if os.path.exists(dst):
            os.chmod(dst, 0o644)
        os.replace(tmp, dst)
        os.chmod(dst, 0o444)
        row = dict(role=role, standard_file=os.path.basename(dst), source_file=sel[role], source_md5=src_md5,
                   source_content_md5=src_cmd5, content_md5=out_md5, records=str(n), modification=mod,
                   note=sel.get('note', '') if role == 'gff' else '',
                   created=datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), script=SCRIPT)
        rows.append(row); report.append((role, state, os.path.basename(dst), mod))
    if WRITE:
        with open(mpath + '.tmp', 'w') as f:
            f.write('\t'.join(MANIFEST_COLS) + '\n')
            for r in rows:
                f.write('\t'.join(r.get(c, '') for c in MANIFEST_COLS) + '\n')
        os.replace(mpath + '.tmp', mpath)
    return report


def gffread_role(genome, sel, role, dst, std_gff, prev):
    """CDS or protein made by gffread from the standard GFF3 and the reference."""
    if not os.path.exists(std_gff):
        if not WRITE:
            return [], [(role, 'would create', os.path.basename(dst), 'gffread (after the GFF)')]
        raise SystemExit(f'{genome}: {std_gff} missing for gffread')
    gff_md5 = md5_file(std_gff)
    srcname = f'gffread {"-x" if role == "cds" else "-y"} {os.path.basename(std_gff)}'
    if prev and os.path.exists(dst) and prev['source_md5'] == gff_md5 and prev['source_file'] == srcname \
            and prev['script'] == SCRIPT:
        return [prev], [(role, 'up to date', os.path.basename(dst), prev['modification'])]
    state = 'STALE -> rewrite' if os.path.exists(dst) else 'create'
    if not WRITE:
        return [], [(role, f'would {state}', os.path.basename(dst), 'gffread')]
    text, ref = gffread_fasta(genome, std_gff, role)
    tmp, out_md5 = write_bgzip([text], dst)
    h = hashlib.md5()
    with gzip.open(tmp, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    if h.hexdigest() != out_md5:
        os.remove(tmp)
        raise SystemExit(f'{genome}: {role} bgzip round-trip md5 mismatch')
    if os.path.exists(dst):
        os.chmod(dst, 0o644)
    os.replace(tmp, dst)
    os.chmod(dst, 0o444)
    mod = (f'made by gffread {"-x" if role == "cds" else "-y"} from the standard GFF3 and '
           f'assembly/{os.path.basename(ref)}' + ("; stop '.' -> '*'" if role == 'protein' else ''))
    row = dict(role=role, standard_file=os.path.basename(dst), source_file=srcname, source_md5=gff_md5,
               source_content_md5='', content_md5=out_md5, records=str(text.count('>')), modification=mod,
               note='', created=datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), script=SCRIPT)
    return [row], [(role, state, os.path.basename(dst), mod)]


def write_readme():
    out = ['# Standard annotation files', '',
           f'Generated by `genome-whisperer/scripts/{SCRIPT.split()[0]}` on '
           f'{datetime.datetime.now():%Y-%m-%d %H:%M}. Do not edit by hand: rerun the script.', '',
           'Each genome\'s chosen GFF3, CDS and protein FASTA are copied, bgzipped, to',
           '`<species>/<version>/annotation/<species>_<version>_{genes.gff3,cds.fasta,protein.fasta}.gz`.',
           'Copies are the original content unchanged unless *modification* says otherwise.',
           'Per-genome detail (md5s, record counts, dates) is in `annotation/standard_files.tsv`.', '',
           'Files were chosen by building every candidate with genome-whisperer CreateSnpEffDB and checking',
           'them against snpEff\'s input rules (seqids match the reference, Parent= matches an ID, exon + CDS',
           'per transcript, one CDS/protein record per transcript, CDS/protein check under 2-3 % errors).', '',
           '| Genome | Role | Standard file | Source file | Records | Modification |',
           '|---|---|---|---|---|---|']
    notes = []
    for genome in sorted(SELECTION):
        rows = read_manifest(os.path.join(ROOT, genome, 'annotation', 'standard_files.tsv'))
        for role, _ in ROLES:
            r = rows.get(role)
            if r:
                out.append(f'| {genome} | {role} | `{r["standard_file"]}` | `{r["source_file"]}` | {r["records"]} | {r["modification"]} |')
            else:
                out.append(f'| {genome} | {role} | *not yet written* | `{SELECTION[genome][role]}` | | |')
        if SELECTION[genome].get('note'):
            notes.append(f'- **{genome}**: {SELECTION[genome]["note"]}')
    out += ['', '## Why these files', ''] + notes
    out += ['', '## Not standardised', ''] + [f'- **{g}**: {why}' for g, why in sorted(NOT_STANDARDISED.items())]
    path = os.path.join(ROOT, 'STANDARD_FILES.md')
    with open(path + '.tmp', 'w') as f:
        f.write('\n'.join(out) + '\n')
    os.replace(path + '.tmp', path)


def main():
    todo = [g for g in SELECTION if not ONLY or g in ONLY]
    unknown = [g for g in ONLY if g not in SELECTION]
    if unknown:
        raise SystemExit(f'not in SELECTION: {unknown}')
    for g in sorted(todo):
        for role, state, name, mod in do_genome(g, SELECTION[g]):
            print(f'{g:38} {role:8} {state:18} {name:55} {mod}', flush=True)
    if WRITE:
        write_readme()
        print(f'\nwrote {os.path.join(ROOT, "STANDARD_FILES.md")}')
    else:
        print('\ndry run: nothing written (use --write)')


if __name__ == '__main__':
    main()
