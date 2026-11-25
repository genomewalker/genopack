"""CLI regression: dedup removes only sequence-identical genomes and its groups TSV says why.

Usage: python3 dedup_sequence_confirm.py <genopack binary> <tmp parent dir>
"""
import csv
import hashlib
import pathlib
import random
import subprocess
import sys
import tempfile

binary = sys.argv[1]

def run(*args):
    p = subprocess.run([binary, *map(str, args)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    assert p.returncode == 0, p.stdout + p.stderr
    return p.stdout + p.stderr

def wrap(seq, width):
    return ''.join(seq[i:i + width] + '\n' for i in range(0, len(seq), width))

rng = random.Random(20261023)
def rand_seq(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


a = rand_seq(6000)
b1 = rand_seq(6000)
b2 = b1[:3000] + ('A' if b1[3000] != 'A' else 'C') + b1[3001:]   # one SNP, same length
c = rand_seq(6000)
x, y = rand_seq(3000), rand_seq(3000)

def contigs(acc, *seqs):
    return ''.join(f'>{acc} c{i}\n' + wrap(s, 80) for i, s in enumerate(seqs))

GCF, GCA, RSGB = 'GCF_000000001.1', 'GCA_000000001.1', 'RSGB23-1_GCF-000000001-V1_GENO_1'
# accession -> (fasta text, completeness). Order fixes genome ids: C2 (one base longer) sits between C1 and C3.
genomes = {
    'A1': ('>A1 first\n' + wrap(a, 80), 90),
    'A2': ('>A2 other header\r\n' + wrap(a, 60).replace('\n', '\r\n'), 95),
    'B1': ('>B1\n' + wrap(b1, 80), 90),
    'B2': ('>B2\n' + wrap(b2, 80), 80),
    'C1': ('>C1\n' + wrap(c, 80), 80),
    'C2': ('>C2\n' + wrap(c + 'A', 80), 99),
    'C3': ('>C3\n' + wrap(c, 70), 70),
    RSGB: (contigs(RSGB, x, y), 100),
    GCA: (contigs(GCA, x, y), 99),
    GCF: (contigs(GCF, y, x), 50),                               # same contigs, other order
    'SPLIT': (contigs('SPLIT', (x + y)[:2000], (x + y)[2000:]), 100),   # same residues, other contig break
}
# Second part: duplicates of A and C that only a cross-part comparison can see.
part1 = {
    'GCF_000000002.1': ('>GCF_000000002.1\n' + wrap(a, 80), 10),
    'Z9': ('>Z9\n' + wrap(c, 50), 100),
}

with tempfile.TemporaryDirectory(prefix='genopack-dedup-', dir=sys.argv[2]) as tmp:
    d = pathlib.Path(tmp)

    def build(pack, members):
        rows = []
        for acc, (text, comp) in members.items():
            (d / f'{acc}.fa').write_text(text)
            rows.append(f'{acc}\td__Bacteria;p__P;c__C;o__O;f__F;g__G;s__G sp\t{d / acc}.fa\t{comp}\n')
        (d / 'input.tsv').write_text('accession\ttaxonomy\tfile_path\tcompleteness\n' + ''.join(rows))
        run('build', '-i', d / 'input.tsv', '-o', pack)

    def groups(target, name, *extra):
        out = d / name
        run('dedup', target, '--groups', out, *extra)
        with out.open() as f:
            return {r['accession']: r for r in csv.DictReader(f, delimiter='\t')}

    def live(pack):
        out = d / 'all.fa'
        run('extract', pack, '-o', out)
        return {line[1:].split()[0] for line in out.read_text().splitlines() if line.startswith('>')}

    pack = d / 'tiny.gpk'
    build(pack, genomes)
    before = hashlib.sha256(pack.read_bytes()).hexdigest()
    g = groups(pack, 'dry.tsv', '--dry-run')
    assert hashlib.sha256(pack.read_bytes()).hexdigest() == before, 'dry run modified the archive'

    # Fixture preconditions: each set really is a fingerprint+length candidate group.
    for same in (('A1', 'A2'), ('B1', 'B2'), ('C1', 'C3'), (GCF, GCA, RSGB, 'SPLIT')):
        assert len({g[acc]['candidate_group'] for acc in same}) == 1, (same, g)
    assert 'C2' not in g, g

    # Keep rule: GCF_ before GCA_ before other names, then smallest accession; completeness plays no part.
    expected = {'A1': 'keep', 'A2': 'remove', 'B1': 'distinct', 'B2': 'distinct', 'C1': 'keep', 'C3': 'remove',
                GCF: 'keep', GCA: 'remove', RSGB: 'remove', 'SPLIT': 'distinct'}
    action = {acc: r['action'] for acc, r in g.items()}
    assert action == expected, action
    assert g['A1']['sequence_hash'] == g['A2']['sequence_hash'] != g['B1']['sequence_hash'] != g['B2']['sequence_hash']
    assert g[GCF]['sequence_hash'] == g[GCA]['sequence_hash'] != g['SPLIT']['sequence_hash']
    assert {r['part'] for r in g.values()} == {'tiny.gpk'}, g

    groups(pack, 'real.tsv')
    assert live(pack) == {'A1', 'B1', 'B2', 'C1', 'C2', GCF, 'SPLIT'}, live(pack)

    again = groups(pack, 'again.tsv', '--dry-run')
    assert {acc: r['action'] for acc, r in again.items()} == dict.fromkeys(('B1', 'B2', GCF, 'SPLIT'), 'distinct'), again

    # Two parts: the kept copy of A is in part 1, the kept copy of C in part 0 (C3, since C1 is demoted).
    parts = d / 'parts'
    parts.mkdir()
    build(parts / 'part_0.gpk', genomes)
    build(parts / 'part_1.gpk', part1)
    x = groups(parts, 'cross.tsv', '--threads', 2, '--demote', 'A,C1')   # C1 is kept only if it has no twin
    assert {acc: r['action'] for acc, r in x.items()} == {
        **expected, 'GCF_000000002.1': 'keep', 'A1': 'remove', 'C1': 'remove', 'C3': 'keep', 'Z9': 'remove'}, x
    assert x['Z9']['part'] == 'part_1.gpk' and x['C1']['part'] == 'part_0.gpk', x
    assert live(parts / 'part_0.gpk') == {'B1', 'B2', 'C3', 'C2', GCF, 'SPLIT'}
    assert live(parts / 'part_1.gpk') == {'GCF_000000002.1'}

print('dedup_sequence_confirm: PASS')
