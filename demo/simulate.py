#!/usr/bin/env python3
"""Simulate the demo data sets (seeded, so the output is the same on every run).

    python3 demo/simulate.py path/to/NC_000913.3.fasta

The E. coli K-12 MG1655 genome (NC_000913.3) supplies the 16S reference. The PacBio reference is
demo/pacbio/MG1655_lac_region.gbk: NCBI's annotated GenBank record of NC_000913.3:340001-370000
(efetch, rettype=gbwithparts), kept in the repo. The ONT plasmids are invented here: random
sequence with open reading frames, written as annotated GenBank. Each data set gets a truth.tsv
listing the variants put into the reads (1-based positions on the reference).

  illumina/  16S rRNA gene (rrsA, 27F-1492R amplicon), 6 samples of 2 x 150 bp read pairs from
             random fragments, ~240x each: a fixed SNP and minor SNPs at 10-50%, varying by sample.
  pacbio/    30 kb of MG1655 around the lac operon (annotated), HiFi reads (~12 kb, 99.8%
             accurate), ~50x, 2 samples: strain A (fixed SNPs and indels), and a 50/50 mix of
             strains A and B (plus 'het' SNPs and indels, including a 299 bp deletion).
  ont/       two invented plasmids (pSIM1 4.2 kb, pSIM2 6.6 kb), 4 barcoded samples: two pSIM1
             clones with different variants, pSIM2, and both plasmids together; ~150 reads per
             plasmid (mostly full length, from a random point of the circle), ~97% accurate
             with homopolymer errors.
"""
import gzip, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = str.maketrans('ACGTN', 'TGCAN')
rc = lambda s: s.translate(COMP)[::-1]


def read_fasta(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>')).upper()


def read_genbank(path):
    """[(name, seq)] from a multi-record GenBank file"""
    out, name, seq, in_seq = [], None, [], False
    for line in open(path):
        if line.startswith('LOCUS'):
            name, seq, in_seq = line.split()[1], [], False
        elif line.startswith('ORIGIN'):
            in_seq = True
        elif line.startswith('//'):
            out.append((name, ''.join(seq).upper()))
            in_seq = False
        elif in_seq:
            seq.append(''.join(c for c in line if c.isalpha()))
    return out


def write_fasta(path, name, seq):
    with open(path, 'w') as f:
        f.write(f'>{name}\n')
        for i in range(0, len(seq), 80):
            f.write(seq[i:i + 80] + '\n')


def write_fastq_gz(path, records):
    # mtime=0: the same bytes on every run
    with open(path, 'wb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', mtime=0) as f:
        for name, seq, qual in records:
            f.write(f'@{name}\n{seq}\n+\n{qual}\n'.encode())


def apply_variants(ref, variants):
    """variants: [(pos0, ref_allele, alt_allele)], non-overlapping; returns the new sequence"""
    out, last = [], 0
    for pos, r, a in sorted(variants):
        assert ref[pos:pos + len(r)] == r, (pos, r, ref[pos:pos + len(r)])
        out.append(ref[last:pos]); out.append(a); last = pos + len(r)
    out.append(ref[last:])
    return ''.join(out)


def write_truth(path, rows):
    with open(path, 'w') as f:
        f.write('sample\tcontig\tpos\tref\talt\tfraction\tnote\n')
        for r in rows:
            f.write('\t'.join(map(str, r)) + '\n')


def pick_snp(rnd, seq, pos):
    return rnd.choice([b for b in 'ACGT' if b != seq[pos]])


def add_errors(rnd, seq, sub, ins, dele, homopolymer=0.0):
    """Sequencing errors: substitutions, insertions, deletions per base; with `homopolymer`,
    runs of >= 4 identical bases are also lengthened or shortened by 1 with that probability."""
    out, i, n = [], 0, len(seq)
    while i < n:
        j = i
        while j < n and seq[j] == seq[i]:
            j += 1
        run = j - i
        if homopolymer and run >= 4 and rnd.random() < homopolymer:
            run += rnd.choice((-1, 1))
        for _ in range(run):
            x = rnd.random()
            if x < dele:
                continue
            if x < dele + sub:
                out.append(rnd.choice([b for b in 'ACGT' if b != seq[i]]))
            else:
                out.append(seq[i])
            if rnd.random() < ins:
                out.append(rnd.choice('ACGT'))
        i = j
    return ''.join(out)


def quals(rnd, n, lo, hi):
    return ''.join(chr(33 + rnd.randint(lo, hi)) for _ in range(n))


class Mixture:
    """A sample's copies of one reference: [(weight, [variants])], weights summing to 1.
    pick() returns one copy's sequence, at random by weight."""
    def __init__(self, ref, haps):
        self.haps = [(w, apply_variants(ref, v), v) for w, v in haps]

    def pick(self, rnd):
        x = rnd.random()
        for w, seq, _ in self.haps:
            x -= w
            if x < 0:
                return seq
        return self.haps[-1][1]

    def truth(self, sample, contig, notes):
        """rows for truth.tsv: each variant with the share of copies that carry it"""
        frac = {}
        for w, _, vs in self.haps:
            for v in vs:
                frac[v] = frac.get(v, 0) + w
        return [(sample, contig, p + 1, r, a, round(f, 3), notes.get((p, r, a), ''))
                for (p, r, a), f in sorted(frac.items())]


# ---------------------------------------------------------------------------------------------
def illumina_16s(genome, rnd):
    d = os.path.join(HERE, 'illumina'); os.makedirs(d, exist_ok=True)
    ref = genome[4035536:4037040]  # rrsA, 27F..1492R (1,504 bp)
    name = 'rrsA_16S'
    write_fasta(os.path.join(d, '16S_rrsA.fasta'), name, ref)
    snp = lambda p: (p, ref[p], pick_snp(rnd, ref, p))
    F, m1, m2, p1, p2 = snp(400), snp(700), snp(1150), snp(250), snp(980)
    notes = {F: 'SNP', m1: 'SNP (other rrn copy)', m2: 'SNP (other rrn copy)', p1: 'SNP', p2: 'SNP'}
    samples = {
        'S1': [(1.0, [F])],
        'S2': [(0.85, [F]), (0.15, [F, m1, m2])],
        'S3': [(0.7, [F]), (0.3, [F, m1, m2])],
        'S4': [(1.0, [])],
        'S5': [(0.9, [F]), (0.1, [F, p1])],
        'S6': [(0.5, [F]), (0.5, [F, p2])],
    }
    truth = []
    for sample, haps in samples.items():
        mix = Mixture(ref, haps)
        truth += mix.truth(sample, name, notes)
        r1, r2 = [], []
        for k in range(1200):
            hap = mix.pick(rnd)
            ins = max(160, min(len(hap), int(rnd.gauss(320, 60))))
            s = rnd.randint(0, len(hap) - ins)
            frag = hap[s:s + ins]
            a, b = frag[:150], rc(frag)[:150]
            # errors rise towards the 3' end of each read
            a = ''.join(rnd.choice('ACGT') if rnd.random() < 0.001 + 0.004 * i / 150 else c for i, c in enumerate(a))
            b = ''.join(rnd.choice('ACGT') if rnd.random() < 0.002 + 0.006 * i / 150 else c for i, c in enumerate(b))
            qa = ''.join(chr(33 + max(12, 38 - i // 10 + rnd.randint(-2, 2))) for i in range(len(a)))
            qb = ''.join(chr(33 + max(10, 36 - i // 8 + rnd.randint(-3, 2))) for i in range(len(b)))
            r1.append((f'sim16S_{sample}:{k} 1:N:0', a, qa)); r2.append((f'sim16S_{sample}:{k} 2:N:0', b, qb))
        write_fastq_gz(os.path.join(d, f'16S_{sample}_R1.fastq.gz'), r1)
        write_fastq_gz(os.path.join(d, f'16S_{sample}_R2.fastq.gz'), r2)
    write_truth(os.path.join(d, 'truth.tsv'), truth)


def pacbio_hifi(genome, rnd):
    d = os.path.join(HERE, 'pacbio')
    (name, ref), = read_genbank(os.path.join(d, 'MG1655_lac_region.gbk'))
    assert ref == genome[340000:370000], 'MG1655_lac_region.gbk is not NC_000913.3:340001-370000'
    # in both strains (A and B), and only in strain B
    fixed = [(2500, ref[2500], pick_snp(rnd, ref, 2500)), (9100, ref[9100], pick_snp(rnd, ref, 9100)),
             (15500, ref[15500:15504], ref[15500]),                      # 3 bp deletion
             (21000, ref[21000], ref[21000] + 'GATTACA'),                # 7 bp insertion
             (26700, ref[26700], pick_snp(rnd, ref, 26700))]
    het = [(4200, ref[4200], pick_snp(rnd, ref, 4200)), (7350, ref[7350], pick_snp(rnd, ref, 7350)),
           (11800, ref[11800:11802], ref[11800]),                        # 1 bp deletion
           (13000, ref[13000:13300], ref[13000]),                        # 299 bp deletion
           (18400, ref[18400], pick_snp(rnd, ref, 18400)),
           (23600, ref[23600], ref[23600] + 'TT'),                       # 2 bp insertion
           (28900, ref[28900], pick_snp(rnd, ref, 28900))]
    kind = lambda v: 'SNP' if len(v[1]) == len(v[2]) else f'{abs(len(v[1]) - len(v[2]))} bp ' + ('deletion' if len(v[1]) > len(v[2]) else 'insertion')
    notes = {v: kind(v) + (' (strain B)' if v in het else '') for v in fixed + het}
    samples = {'strainA': [(1.0, fixed)], 'mixAB': [(0.5, fixed), (0.5, fixed + het)]}
    truth = []
    for sample, haps in samples.items():
        mix = Mixture(ref, haps)
        truth += mix.truth(sample, name, notes)
        reads, bases, k = [], 0, 0
        while bases < 50 * len(ref):
            hap = mix.pick(rnd)
            n = max(3000, min(len(hap), int(rnd.gauss(12000, 3000))))
            s = rnd.randint(-n // 2, len(hap) - n // 2)  # reads may hang off the ends: shortened
            frag = hap[max(0, s):min(len(hap), s + n)]
            if len(frag) < 1500:
                continue
            if rnd.random() < 0.5:
                frag = rc(frag)
            seq = add_errors(rnd, frag, sub=0.0005, ins=0.0005, dele=0.0005, homopolymer=0.02)
            reads.append((f'm84000_sim_{sample}/{k}/ccs', seq, quals(rnd, len(seq), 25, 41)))
            bases += len(frag); k += 1
        write_fastq_gz(os.path.join(d, f'{sample}.fastq.gz'), reads)
    write_truth(os.path.join(d, 'truth.tsv'), truth)


# Invented plasmids: random sequence (50% GC) with open reading frames (ATG, random sense codons,
# TAA) on both strands, and an origin region. Names and products say they are simulated.
PLASMIDS = [
    ('pSIM1', 4200, [('rep_origin', 300, 900, 1, 'ori', 'origin of replication (simulated)'),
                     ('CDS', 1100, 2000, 1, 'simA', 'replication protein (simulated)'),
                     ('CDS', 2300, 3100, -1, 'simB', 'resistance marker (simulated)'),
                     ('CDS', 3300, 3900, 1, 'simC', 'hypothetical protein (simulated)')]),
    ('pSIM2', 6600, [('rep_origin', 200, 700, 1, 'ori', 'origin of replication (simulated)'),
                     ('CDS', 900, 2400, 1, 'simD', 'replication protein (simulated)'),
                     ('CDS', 2700, 3600, -1, 'simE', 'resistance marker (simulated)'),
                     ('CDS', 3900, 5400, 1, 'simF', 'transposase (simulated)'),
                     ('CDS', 5600, 6300, -1, 'simG', 'hypothetical protein (simulated)')]),
]
STOPS = {'TAA', 'TAG', 'TGA'}


def random_dna(rnd, n):
    return ''.join(rnd.choice('ACGT') for _ in range(n))


def random_orf(rnd, n):
    """n bp (a multiple of 3): ATG, sense codons, TAA"""
    codons = []
    while len(codons) < n // 3 - 2:
        c = random_dna(rnd, 3)
        if c not in STOPS:
            codons.append(c)
    return 'ATG' + ''.join(codons) + 'TAA'


def make_plasmid(rnd, length, features):
    seq = list(random_dna(rnd, length))
    for kind, s, e, strand, _, _ in features:
        if kind == 'CDS':
            n = (e - s) // 3 * 3
            orf = random_orf(rnd, n)
            seq[s:s + n] = orf if strand > 0 else rc(orf)
    return ''.join(seq), [(k, s, s + (e - s) // 3 * 3 if k == 'CDS' else e, st, g, p) for k, s, e, st, g, p in features]


def write_genbank(path, records):
    """records: [(name, seq, features)], features (type, start0, end0, strand, name, product)"""
    with open(path, 'w') as f:
        for name, seq, features in records:
            f.write(f'LOCUS       {name:<16}{len(seq):>11} bp    DNA     circular SYN 01-JAN-2026\n')
            f.write(f'DEFINITION  {name}, simulated plasmid (wasp demo data).\n')
            f.write('FEATURES             Location/Qualifiers\n')
            f.write(f'     source          1..{len(seq)}\n                     /organism="synthetic construct"\n'
                    '                     /mol_type="other DNA"\n')
            for kind, s, e, strand, gene, product in features:
                loc = f'{s + 1}..{e}' if strand > 0 else f'complement({s + 1}..{e})'
                f.write(f'     {kind:<16}{loc}\n')
                if kind == 'CDS':
                    f.write(f'                     /gene="{gene}"\n')
                else:
                    f.write(f'                     /label="{gene}"\n')
                f.write(f'                     /product="{product}"\n' if kind == 'CDS' else f'                     /note="{product}"\n')
            f.write('ORIGIN\n')
            s = seq.lower()
            for i in range(0, len(s), 60):
                f.write(f'{i + 1:>9} ' + ' '.join(s[j:j + 10] for j in range(i, min(i + 60, len(s)), 10)) + '\n')
            f.write('//\n')


def plasmid_variants(rnd, seq, taken):
    """2 SNPs and a 1 bp deletion, >= 10 bp apart and away from `taken`; the deleted base differs
    from both neighbours, so aligners place the deletion exactly there (not elsewhere in a run)"""
    while True:
        pos = sorted(rnd.sample(range(50, len(seq) - 50, 10), 3))
        if seq[pos[1] + 1] not in (seq[pos[1]], seq[pos[1] + 2]) and not any(abs(p - q) < 10 for p in pos for q in taken):
            break
    taken.extend(pos)
    return [(pos[0], seq[pos[0]], pick_snp(rnd, seq, pos[0])),
            (pos[1], seq[pos[1]:pos[1] + 2], seq[pos[1]]),
            (pos[2], seq[pos[2]], pick_snp(rnd, seq, pos[2]))]


def ont_plasmids(rnd):
    d = os.path.join(HERE, 'ont'); os.makedirs(d, exist_ok=True)
    plasmids = {}
    for name, length, features in PLASMIDS:
        seq, feats = make_plasmid(rnd, length, features)
        plasmids[name] = (seq, feats)
    write_genbank(os.path.join(d, 'plasmids.gbk'), [(n, s, f) for n, (s, f) in plasmids.items()])
    s1, s2 = plasmids['pSIM1'][0], plasmids['pSIM2'][0]
    t1, t2 = [], []
    v1a, v1b, v2 = plasmid_variants(rnd, s1, t1), plasmid_variants(rnd, s1, t1), plasmid_variants(rnd, s2, t2)
    notes = {v: 'SNP' if len(v[1]) == len(v[2]) else '1 bp deletion' for v in v1a + v1b + v2}
    samples = {                                   # plasmid -> its copies in the sample
        'barcode01': {'pSIM1': [(1.0, v1a)]},
        'barcode02': {'pSIM1': [(1.0, v1b)]},     # another clone
        'barcode03': {'pSIM2': [(1.0, v2)]},
        'barcode04': {'pSIM1': [(1.0, v1a)], 'pSIM2': [(1.0, v2)]},
    }
    truth = []
    for sample, content in samples.items():
        reads = []
        for plasmid, haps in content.items():
            mix = Mixture(plasmids[plasmid][0], haps)
            truth += mix.truth(sample, plasmid, notes)
            for k in range(150):
                hap = mix.pick(rnd)
                # circular plasmid opened at a random point: mostly full length, some fragments
                n = len(hap) if rnd.random() < 0.7 else rnd.randint(400, len(hap))
                s = rnd.randrange(len(hap))
                frag = (hap + hap)[s:s + n]
                if rnd.random() < 0.5:
                    frag = rc(frag)
                r = add_errors(rnd, frag, sub=0.008, ins=0.005, dele=0.01, homopolymer=0.15)
                reads.append((f'sim-{sample}-{plasmid}-{k}', r, quals(rnd, len(r), 8, 30)))
        rnd.shuffle(reads)
        write_fastq_gz(os.path.join(d, f'{sample}.fastq.gz'), reads)
    write_truth(os.path.join(d, 'truth.tsv'), truth)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    genome = read_fasta(sys.argv[1])
    assert len(genome) == 4641652, 'expected E. coli K-12 MG1655, NC_000913.3'
    illumina_16s(genome, random.Random(16))
    pacbio_hifi(genome, random.Random(84))
    ont_plasmids(random.Random(10))
