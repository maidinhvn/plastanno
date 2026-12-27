#!/usr/bin/env python3
"""A gap in the alignment of a gene without introns (accD, rpl22) is closed when one frame runs through it.

The two ends of such a call can already be right. ORF completion then changed nothing, and the
gap went back as an "intron": 141 to 2475 bp were cut out of the gene in about one genome of
forty, and GenBank has one exon at every one of these places where it has the gene.
Run directly: python3 tests/test_false_intron.py
"""
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from plastanno.annotate import special_cases as SC          # noqa: E402
from plastanno.core.feature import Feature                  # noqa: E402

checks = failed = 0


def check(what, got, want):
    global checks, failed
    checks += 1
    if got != want:
        failed += 1
        print("FAIL %s: got %r, want %r" % (what, got, want))


R = random.Random(11)
CODONS = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
          if a + b + c not in ("TAA", "TAG", "TGA", "ATG", "GTG", "TTG", "ACG")]
codons = lambda n: "".join(R.choice(CODONS) for _ in range(n))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))

LEFT, GAP, RIGHT = codons(150), codons(120), codons(180)
GENE = "ATG" + LEFT + GAP + RIGHT + "TAA"
A = 3 + len(LEFT)                       # the gap, in the gene
B = A + len(GAP)
FLANK = 5000
# a stop in every frame on both strands directly beside the gene, so that no longer frame exists
WALL = "TTAACTAACTAA"
genome_of = lambda gene: codons(FLANK // 3) + WALL + gene + WALL + codons(FLANK // 3)
S0 = FLANK // 3 * 3 + len(WALL)

db = Path(tempfile.mkdtemp())
from Bio.Seq import Seq                                     # noqa: E402
whole = str(Seq(GENE).translate(table=11)).rstrip("*")
for name in ("accD", "petB"):
    (db / (name + ".fasta")).write_text("".join(">r%d\n%s\n" % (i, whole) for i in range(3)))
CAT = {"accD": {"n_exons": 1}, "petB": {"n_exons": 2}}


def call(gene=GENE, strand=1, name="accD", a=A, b=B, shift=0, end=None):
    """The call with a gap a..b on a genome that holds `gene`; the genome turned by `shift`."""
    g = genome_of(gene)
    n = len(gene) if end is None else end
    ex = [(S0, S0 + a), (S0 + b, S0 + n)]
    if strand == -1:
        g = rc(g)
        ex = sorted((len(g) - e, len(g) - s) for s, e in ex)
    lo, hi = ex[0][0], ex[-1][1]
    if shift:                           # position 1 lies `shift` bp inside the call
        k = lo + shift
        g = g[k:] + g[:k]
        turn = lambda p: (p - k) % len(g)
        arcs = []
        for s, e in ex:
            s, e = turn(s), turn(e - 1) + 1
            arcs += [(s, e)] if s < e else [(0, e), (s, len(g))]
        ex, lo, hi = sorted(arcs), turn(lo), turn(hi - 1) + 1
    f = Feature(gene_name=name, gene_type="CDS", start=lo, end=hi, strand=strand, engine="A",
                exons=list(ex), has_intron=True)
    before = (f.start, f.end, list(f.exons))
    SC.complete_single_exon_orfs([f], g, CAT, str(db))
    return f, before, g


for strand in (1, -1):
    f, before, g = call(strand=strand)
    check("strand %d: one exon over the whole gene" % strand, f.exons, [before[:2]])
    check("strand %d: the ends stay" % strand, (f.start, f.end), before[:2])
    check("strand %d: no intron is noted" % strand, f.has_intron, False)
    check("strand %d: the reason is noted" % strand,
          any("not an intron" in n for n in f.notes), True)
    seq = g[f.start:f.end]
    check("strand %d: the protein is whole" % strand,
          str(Seq(seq if strand == 1 else rc(seq)).translate(table=11)), whole + "*")

    f, before, g = call(strand=strand, shift=200)
    check("strand %d: across position 1" % strand, (sorted(f.exons), f.start > f.end),
          ([(0, len(GENE) - 200), (len(g) - 200, len(g))], True))

    stop = GENE[:A + 60] + "TAA" + GENE[A + 63:]
    f, before, g = call(stop, strand)
    check("strand %d: a stop in the gap, left alone" % strand, f.exons, before[2])

    odd = GENE[:A + 60] + "C" + GENE[A + 60:]
    f, before, g = call(odd, strand, b=B + 1)
    check("strand %d: a gap that is not whole codons, left alone" % strand, f.exons, before[2])

    # without T there is no stop in any frame: only the length tells that the frame is broken
    even = "ATG" + LEFT + "".join(R.choice("ACG") for _ in range(len(GAP + RIGHT) + 1)) + "TAA"
    f, before, g = call(even, strand, b=B + 1)
    check("strand %d: not whole codons and no stop either, left alone" % strand, f.exons,
          before[2])

    f, before, g = call(strand=strand, name="petB")
    check("strand %d: a gene that has introns, left alone" % strand,
          (f.exons, f.has_intron), (before[2], True))

print("%d checks, %d failed" % (checks, failed))
sys.exit(1 if failed else 0)
