#!/usr/bin/env python3
"""Write a genome-whisperer gene description file for every genome that has a
usable source, as
    <genomes>/<species>/<version>/annotation/<species>_<version>_gene_descriptions.txt
for --gene-description-tsv (CreateSuperVcf, VariantAnnotation, AddGeneDescriptions,
GeneSpace).

    scripts/make-gene-descriptions.py                 # dry run: coverage per genome
    scripts/make-gene-descriptions.py --write         # write the files
    scripts/make-gene-descriptions.py --write melon/v4 tomato/ITAG5.0

The file is "gene_id<TAB>description" with a header. genome-whisperer joins it
exactly on the snpEff Gene_ID or Feature_ID (transcript) column, choosing the one
that overlaps more, so every description is written for both the gene and each
of its transcripts, under the IDs snpEff gives them: the GFF's gene_id /
transcript_id attribute when there is one, else its ID (NCBI GFFs keep their
gene- / rna- prefixes). Several descriptions for one ID are joined with "; ".

Each genome below names its GFF and description source: a 2-column file, a
Phytozome defline / annotation_info file, an Excel sheet, a UniProt-style
3-column file, Ensembl protein FASTA headers, NCBI GFF product= or note= values, or an
InterPro / InterProScan table. Source IDs are matched to the GFF's ID, Name,
gene_id or transcript_id, also without a gene:/transcript:/gene-/rna- prefix,
a Phytozome .v1.0 / .ITAG5.0 suffix, or a .p1 peptide suffix. Rows whose ID is
not in the GFF are dropped and counted.

Python 3 standard library only. GENOMES_DIR [/data/genomes] sets the root.
"""
import gzip, os, re, sys, zipfile
import xml.etree.ElementTree as ET

ROOT = os.environ.get('GENOMES_DIR', '/data/genomes')
WRITE = '--write' in sys.argv
if '-h' in sys.argv or '--help' in sys.argv:
    print(__doc__.strip()); sys.exit(0)
ONLY = [a for a in sys.argv[1:] if not a.startswith('-')]
MAX_PER_ID = 5          # descriptions kept per ID (InterPro gives many)


def op(p):
    return gzip.open(p, 'rt', errors='replace') if p.endswith('.gz') else open(p, errors='replace')


def rows(p, skip_header=True):
    first = True
    for l in op(p):
        l = l.rstrip('\r\n')
        if not l.strip() or l.startswith('#'):
            continue
        f = [x.strip() for x in l.split('\t')]
        if first and skip_header and re.match(r'(?i)^(gene[ _]?id|gene|transcript[ _]?id|transcript|id)$', f[0]):
            first = False
            continue
        first = False
        yield f


# ------------------------------------------------------------------ sources
# Each takes a path and yields (source_id, description).
def two_col(p):
    for f in rows(p):
        if len(f) >= 2:
            yield f[0], ' '.join(x for x in f[1:] if x)


def uniprot_desc(s):    # "YMQ1_CAEEL Putative NipSnap protein OS=... PE=2 SV=4" -> "Putative NipSnap protein"
    return re.sub(r'\s+OS=.*$', '', re.sub(r'^\S+_[A-Z0-9]+\s+', '', s))


def three_col_uniprot(p):   # id, symbol, UniProt description
    for f in rows(p):
        if len(f) >= 3 and f[2]:
            yield f[0], uniprot_desc(f[2])
        elif len(f) == 2:
            yield f[0], f[1]


def defline(p):         # Phytozome: id, pdef, "(1 of 2) description"
    for f in rows(p, skip_header=False):
        if len(f) >= 3:
            yield f[0], re.sub(r'^\(\d+ of \d+\)\s*', '', f[2])


def annotation_info(col):   # Phytozome annotation_info.txt: transcriptName + a description column
    def gen(p):
        hdr = []
        for l in op(p):
            f = [x.strip() for x in l.rstrip('\r\n').split('\t')]
            if l.startswith('#'):
                hdr = [h.lstrip('#') for h in f]
                continue
            i = hdr.index(col) if col in hdr else -1
            if 0 <= i < len(f) and f[i]:
                yield f[2], f[i]
    return gen


def xlsx(p):            # first sheet of an .xlsx, first column id, rest description
    ns = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    z = zipfile.ZipFile(p)
    ss = []
    if 'xl/sharedStrings.xml' in z.namelist():
        for si in ET.fromstring(z.read('xl/sharedStrings.xml')).iter(ns + 'si'):
            ss.append(''.join(t.text or '' for t in si.iter(ns + 't')))
    sheet = sorted(n for n in z.namelist() if re.match(r'xl/worksheets/sheet\d+\.xml$', n))[0]

    def col(ref):
        n = 0
        for ch in re.match(r'[A-Z]+', ref).group():
            n = n * 26 + ord(ch) - 64
        return n - 1
    first = True
    for _, row in ET.iterparse(z.open(sheet)):
        if row.tag != ns + 'row':
            continue
        vals = {}
        for c in row.iter(ns + 'c'):
            t, v = c.get('t'), c.find(ns + 'v')
            if t == 'inlineStr':
                s = ''.join(x.text or '' for x in c.iter(ns + 't'))
            elif v is None:
                s = ''
            elif t == 's':
                s = ss[int(v.text)]
            else:
                s = v.text
            vals[col(c.get('r'))] = s.strip()
        row.clear()
        if not vals:
            continue
        f = [vals.get(i, '') for i in range(max(vals) + 1)]
        if first:
            first = False
            if re.match(r'(?i)^gene[ _]?id$', f[0]):
                continue
        if len(f) >= 2:
            yield f[0], ' '.join(x for x in f[1:] if x)


def ensembl_pep(p):     # >Bo7g103870.1 pep ... transcript:Bo7g103870.1 ... description:CASP-like protein [Source:...]
    for l in op(p):
        if l.startswith('>') and ' description:' in l:
            m = re.search(r' transcript:(\S+)', l)
            tid = m.group(1) if m else l[1:].split()[0]
            d = l.split(' description:', 1)[1]
            d = re.sub(r'\s*\[Source:[^\]]*\]|\s*\(projected from [^)]*\)', '', d).strip()
            yield tid, d


def ncbi_product(p):    # NCBI GFF: product= on mRNA / CDS lines, keyed on the mRNA
    for l in op(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('mRNA', 'CDS'):
            continue
        at = attrs(f[8])
        prod = at.get('product', '')
        if not prod:
            continue
        key = at.get('ID') if f[2] == 'mRNA' else at.get('Parent', '').split(',')[0]
        if key:
            yield key, prod


def interproscan(p):    # InterProScan TSV: InterPro description (col 13), else the member database's (col 6)
    for f in rows(p, skip_header=False):
        if len(f) >= 13 and f[12] and f[12] != '-':
            yield f[0], f[12]
        elif len(f) >= 6 and f[5] and f[5] != '-':
            yield f[0], f[5]


def interpro_list(p):   # id, count, "IPR013057; description", ...
    for f in rows(p, skip_header=False):
        for x in f[2:]:
            if ';' in x:
                yield f[0], x.split(';', 1)[1]


def gff_note(p):       # GFF gene note= (DHW30006: "desc (v1_id:...,v2_id:...)")
    for l in op(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'gene':
            continue
        a = attrs(f[8])
        if a.get('ID') and a.get('note'):
            yield a['ID'], re.sub(r'\s*\(v1_id:[^)]*\)\s*$', '', a['note'])


def at(fn, name):
    return lambda a: fn(os.path.join(a, name))


def chain(*srcs):
    def gen(a):
        for fn, name in srcs:
            yield from fn(os.path.join(a, name))
    return gen


# genome -> (GFF files in annotation/, source)
GENOMES = {
    'beans/v1.0': (['Pvulgaris_218_v1.0.gene.gff3.gz'],
                   at(annotation_info('arabi-defline'), 'Pvulgaris_218_v1.0.annotation_info.txt')),
    'beans/v2.1': (['Pvulgaris_442_v2.1.gene.gff3.gz'],
                   chain((defline, 'Pvulgaris_442_v2.1.P14.defline.txt.gz'),
                         (annotation_info('Best-hit-arabi-defline'), 'Pvulgaris_442_v2.1.P14.annotation_info.txt.gz'))),
    'cabbage/Boleraceacapitata_446_v1.0': (['Boleraceacapitata_446_v1.0.gene.gff3.gz'],
                   chain((defline, 'Boleraceacapitata_446_v1.0.defline.txt'),
                         (annotation_info('arabi-defline'), 'Boleraceacapitata_446_v1.0.annotation_info.txt'))),
    'cabbage/Bol_JZS': (['Brassica_oleracea_JZS_v2.gene.gff3'],
                   at(interpro_list, 'Brassica_oleracea_JZS_v2.InterPro.gz')),
    'cabbage/Ensemble': (['Brassica_oleracea.BOL.57.gff3.gz'],
                   at(ensembl_pep, 'Brassica_oleracea.BOL.pep.all.fa.gz')),
    'carrot/v3.0': (['Dcarotasubsp_sativus_861_v3.0.gene.gff3'],
                   at(two_col, 'CARROT_v3_gene_descriptions.txt')),
    'maxima/v1.1': (['Cmaxima_v1.1.gff3'],
                   chain((two_col, 'Cmaxima_gene_description_v1.1.txt'),
                         (two_col, 'Cmaxima_gene_description_v1.1.transcript.txt'))),
    'maxima/v2': (['Cmaxima_Rimu_v2.gff3'], at(two_col, 'Cmaxima_Rimu_v2_anno.txt')),
    'melon/v4': (['DHL92_v4.gff3.gz'], at(two_col, 'DHL92_gene_description_v4.txt.gz')),
    'moschata/v1': (['Cmoschata_v1.gff3'], at(two_col, 'Cmoschata_gene_description_v1.txt')),
    'moschata/v2': (['Cmoschata_Rifu_v2.gff3'], at(two_col, 'Cmoschata_Rifu_v2_anno.txt')),
    'onion/DHW30006': (['DHW30006.final.gff3'], at(gff_note, 'DHW30006.final.gff3')),
    'pepo/C39': (['Cpepo_C39.gff3'], at(xlsx, 'Cpepo_C39_anno.xlsx')),
    'pepo/v4.1': (['Cpepo_v4.1.gff3'], at(two_col, 'Cpepo_gene_description_v4.1.txt')),
    'pepper/Chitepin_v2.0': (['Capsicum.annuum.var.glabriusculum_Chiltepin_v2.0.genes.gff.gz'],
                   at(three_col_uniprot, 'Chiltepin_v2.0_gene_descriptors.xls')),   # really a text file
    'pepper/CM334': (['GCA_000512255.2_ASM51225v2_genomic.gff.gz'],
                   at(ncbi_product, 'GCA_000512255.2_ASM51225v2_genomic.gff.gz')),
    'pepper/Grif_1614': (['Grif_1614.gff3.gz'], at(xlsx, 'Grif_1614_gene_annotation.xlsx')),
    'pepper/PI_622928': (['PI_632928.gff3.gz'], at(xlsx, 'PI_632928_gene_annotation.xlsx')),
    'pepper/Zhangshugang': (['Zhangshugang.gff3.gz'], at(xlsx, 'Zhangshugang_gene_annotation.xlsx')),
    'pepper/UCD10Xv1.1': (['GCF_002878395.1_UCD10Xv1.1_genomic_corrected.gff'],
                   at(two_col, 'PEPPER_UCD10XV1.1_transcripts_descriptions.txt')),
    'pepper/Zunlav2': (['Capsicum.annuum.L_Zunla-1_v2.0_genes.gff'],
                   at(three_col_uniprot, 'Zunla-1_v2.0_gene_descriptors.txt')),
    'sweetcorn/Zm-B73-REFERENCE-NAM-5.0': (['Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3'],
                   at(interproscan, 'Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.interproscan.tsv')),
    'tomato/ITAG5.0': (['Slycopersicum_796_ITAG5.0.gene.gff3'],
                   chain((defline, 'Slycopersicum_796_ITAG5.0.defline.txt'),
                         (annotation_info('Best-hit-arabi-defline'), 'Slycopersicum_796_ITAG5.0.annotation_info.txt'))),
    'tomato/v4.1': (['ITAG4.1_gene_models.gff'], at(two_col, 'TOMATO_gene_descriptions.txt')),
    'watermelon/v2.5_97103': (['97103_v2.5.gff3'], at(two_col, '97103_AHRD_v2.5.txt')),
}


# ------------------------------------------------------------------ GFF index
def attrs(s):
    return dict(kv.split('=', 1) for kv in s.strip().strip(';').split(';') if '=' in kv)


def strip_prefix(i):
    return re.sub(r'^(gene|transcript|mRNA|rna|cds)[:-]', '', i)


def gff_index(paths):
    """Features: list of (kind 'g'/'t', snpEff keys, parent feature index or None).
    alias: any name a source might use -> feature index."""
    feats, by_id, alias, parents = [], {}, {}, []
    for p in paths:
        for l in op(p):
            if l.startswith('#'):
                continue
            f = l.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] not in ('gene', 'mRNA', 'transcript'):
                continue
            a = attrs(f[8])
            if 'ID' not in a:
                continue
            kind = 'g' if f[2] == 'gene' else 't'
            own = a.get('gene_id' if kind == 'g' else 'transcript_id')
            keys = [k for k in dict.fromkeys([own, a['ID']]) if k]     # what snpEff may call it
            i = len(feats)
            feats.append((kind, keys))
            parents.append(a.get('Parent', '').split(',')[0] if kind == 't' else '')
            by_id[a['ID']] = i
            for k in (a['ID'], strip_prefix(a['ID']), own, a.get('Name'),
                      re.sub(r'\.(v\d[\w.]*|ITAG5\.0)$', '', strip_prefix(a['ID']))):
                if k:
                    alias.setdefault(k, i)
    parent = [by_id.get(p) if p else None for p in parents]
    return feats, parent, alias


def lookup(sid, alias):
    for k in (sid, re.sub(r'\.p\d+$', '', sid), strip_prefix(sid)):
        if k in alias:
            return alias[k]
    return None


def clean(d):
    d = re.sub(r'\s+', ' ', d).strip().strip(';').strip()
    return '' if d.upper() in ('', 'NA', '.', '-', 'N/A') else d


def main():
    for gv, (gffs, src) in GENOMES.items():
        if ONLY and gv not in ONLY:
            continue
        a = f'{ROOT}/{gv}/annotation'
        missing = [x for x in gffs if not os.path.exists(f'{a}/{x}')]
        if missing:
            print(f'{gv:38} SKIPPED: missing {missing}')
            continue
        feats, parent, alias = gff_index([f'{a}/{x}' for x in gffs])
        children = {}
        for i, p in enumerate(parent):
            if p is not None:
                children.setdefault(p, []).append(i)
        desc = {}                                   # feature index -> [descriptions]

        def add(i, d):
            lst = desc.setdefault(i, [])
            if d not in lst and len(lst) < MAX_PER_ID:
                lst.append(d)
        n = hit = 0
        miss = []
        for sid, d in src(a):
            d = clean(d)
            if not d:
                continue
            n += 1
            i = lookup(sid.strip(), alias)
            if i is None:
                if len(miss) < 3:
                    miss.append(sid)
                continue
            hit += 1
            add(i, d)
            if feats[i][0] == 'g':
                for c in children.get(i, []):
                    add(c, d)
            elif parent[i] is not None:
                add(parent[i], d)
        ng = sum(1 for k, _ in feats if k == 'g')
        nt = len(feats) - ng
        dg = sum(1 for i in desc if feats[i][0] == 'g')
        dt = len(desc) - dg
        sp, ver = gv.split('/')
        out = f'{a}/{sp}_{ver}_gene_descriptions.txt'
        print(f'{gv:38} source rows {n:6}, {100 * hit / max(n, 1):5.1f}% in GFF | described: '
              f'genes {dg}/{ng} ({100 * dg / max(ng, 1):.0f}%), transcripts {dt}/{nt} ({100 * dt / max(nt, 1):.0f}%)'
              + (f' | not in GFF e.g. {", ".join(miss)}' if miss else ''))
        if not WRITE:
            continue
        lines = {}
        for i, ds in desc.items():
            for k in feats[i][1]:
                lines.setdefault(k, '; '.join(ds))
        tmp = out + '.tmp'
        with open(tmp, 'w') as w:
            w.write('gene_id\tdescription\n')
            for k in sorted(lines):
                w.write(f'{k}\t{lines[k]}\n')
        os.replace(tmp, out)
        print(f'    -> {out} ({len(lines)} IDs)')


if __name__ == '__main__':
    main()
