#!/usr/bin/env python3
"""Two faults of 3.2.0.

* A copy without a start codon outside the inverted repeat, beside an intact copy, is a remnant: the
  rpl23 between rbcL and psaI in grasses was written as a third gene.
* Exonerate gives alignments of equal score in a changing order; the output followed that order
  (three identical copies of the rps12 3' exons, NC_061347.1).
Run directly: python3 tests/test_remnant_and_order.py [DIRECTORY OF THE PACKAGE]
"""
import itertools
import random
import sys
from pathlib import Path

sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parent.parent))
from plastanno.annotate import special_cases as SC          # noqa: E402
from plastanno.core import coords as C                      # noqa: E402
from plastanno.core.feature import Feature                  # noqa: E402
from plastanno.identify import engine_a as A                # noqa: E402

checks = failed = 0


def check(what, got, want):
    global checks, failed
    checks += 1
    if got != want:
        failed += 1
        print("FAIL %s: got %r, want %r" % (what, got, want))


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


N = 60000
R = random.Random(11)
BODY = "".join(R.choice(("GCA", "AAA", "CTT", "GGA")) for _ in range(90))
GOOD, NOSTART = "ATG" + BODY + "TAA", "GAT" + BODY + "TAA"
IR = {"LSC": (0, 30000), "IRb": (30000, 42000), "SSC": (42000, 48000), "IRa": (48000, 60000)}


def marks(parts, ir=IR, extra=(), passed=True):
    """parts: (gene, start, sequence, strand); a part may run across position 1. -> marked indices"""
    g = [R.choice("ACGT") for _ in range(N)]
    feats = []
    for gene, s, seq, st in parts:
        for i, b in enumerate(seq if st == 1 else rc(seq)):
            g[(s + i) % N] = b
        e = s + len(seq)
        if e > N:
            f = Feature(gene_name=gene, gene_type="CDS", start=s, end=e - N, strand=st, engine="A",
                        exons=[(0, e - N), (s, N)])
        else:
            f = Feature(gene_name=gene, gene_type="CDS", start=s, end=e, strand=st, engine="A",
                        exons=[(s, e)])
        f.flag = "NEEDS_REVIEW"
        feats.append(f)
    feats += [Feature(gene_name=x, gene_type="CDS", start=100, end=200, strand=1, engine="A")
              for x in extra]
    g = "".join(g)
    out = SC.mark_pseudogenes(feats, g, ir) if passed else SC.mark_pseudogenes(feats, g)
    check("the list returned names what is marked", len(out), sum(f.is_pseudogene for f in feats))
    return [i for i, f in enumerate(feats) if f.is_pseudogene and f.flag == "MEDIUM"
            and "broken copy" in f.pseudogene_reason]


pair = [("rpl23", 35000, GOOD, -1), ("rpl23", 54000, GOOD, 1)]
for st in (1, -1):
    check("a third copy without a start codon, strand %d" % st,
          marks(pair + [("rpl23", 12000, NOSTART, st)]), [2])
check("longer than the gene", marks(pair + [("rpl23", 12000, "GAT" + BODY + BODY + "TAA", 1)]), [2])
check("one intact copy is enough", marks([pair[0], ("rpl23", 12000, NOSTART, 1)]), [1])
check("in the short single-copy region", marks(pair + [("rpl23", 44000, NOSTART, 1)]), [2])
check("with a start codon it stays", marks(pair + [("rpl23", 12000, GOOD, 1)]), [])
for c in ("GTG", "TTG", "ATT", "ATA"):
    check("%s is a start codon of the genetic code" % c,
          marks(pair + [("rpl23", 12000, c + BODY + "TAA", 1)]), [])
check("ACG that RNA editing repairs (rpl2)",
      marks([("rpl2", 35000, GOOD, 1), ("rpl2", 12000, "ACG" + BODY + "TAA", 1)]), [])
check("a stop inside but a start codon, as long as the gene: for review, as before",
      marks(pair + [("rpl23", 12000, "ATG" + BODY[:60] + "TAG" + BODY[63:] + "TAA", 1)]), [])
check("inside a copy of the repeat it stays", marks([pair[0], ("rpl23", 54000, NOSTART, 1)]), [])
check("one base inside the repeat", marks([pair[0], ("rpl23", 29999 - len(NOSTART) + 2, NOSTART, 1)]), [])
check("just before the repeat", marks([pair[0], ("rpl23", 30000 - len(NOSTART), NOSTART, 1)]), [1])
check("the only copy stays", marks([("rpl23", 12000, NOSTART, 1)]), [])
check("no copy is intact", marks([("rpl23", 35000, NOSTART, 1), ("rpl23", 12000, NOSTART, 1)]), [])
check("another gene is not the yardstick", marks([("rpl2", 35000, GOOD, 1), ("rpl23", 12000, NOSTART, 1)]), [])
check("no inverted repeat known", marks(pair + [("rpl23", 12000, NOSTART, 1)], {"LSC": (0, N)}), [])
check("no boundaries given", marks(pair + [("rpl23", 12000, NOSTART, 1)], passed=False), [])
check("outside flowering plants", marks(pair + [("rpl23", 12000, NOSTART, 1)], extra=("chlB", "chlL", "chlN")), [])
check("rps12 has rules of its own", marks([("rps12", 35000, GOOD, 1), ("rps12", 12000, NOSTART, 1)]), [])
# genes across position 1 of the circle: an intact one was taken for a broken one in my own analysis
turn = {"LSC": (6000, 36000), "IRb": (36000, 45000), "SSC": (45000, 57000), "IRa": (57000, 6000)}
away = {"LSC": (50000, 20000), "IRb": (20000, 32000), "SSC": (32000, 38000), "IRa": (38000, 50000)}
for st in (1, -1):
    for cut in (1, 100, 101, 102, 275):
        check("intact, across position 1 (%d, strand %d)" % (cut, st),
              marks([("rpl23", 25000, GOOD, 1), ("rpl23", N - cut, GOOD, st)], away), [])
        check("a remnant across position 1 (%d, strand %d)" % (cut, st),
              marks([("rpl23", 25000, GOOD, 1), ("rpl23", N - cut, NOSTART, st)], away), [1])
        check("in a repeat across position 1 (%d, strand %d)" % (cut, st),
              marks([("rpl23", 40000, GOOD, 1), ("rpl23", N - cut, NOSTART, st)], turn), [])


import inspect                                              # noqa: E402
from plastanno import pipeline                              # noqa: E402
check("the pipeline gives the place of the repeat",
      "mark_pseudogenes(annotations, genome_seq, ir_boundaries)" in inspect.getsource(pipeline.run), True)


# ── the order of Exonerate's alignments ──────────────────────────────────────
def gff(start, end, score, strand="+", sim=90.0):
    row = "region\texonerate:protein2genome:local\t%s\t%d\t%d\t%s\t%s\t.\t%s\n"
    return (row % ("gene", start, end, score, strand, "gene_id 1 ; identity 80.0 ; similarity %.1f" % sim)
            + row % ("cds", start, end, ".", strand, "")
            + row % ("exon", start, end, ".", strand, "insertions 0 ; deletions 0"))


def order(blocks):
    w = C.open_window("A" * 9000, 0, 9000, 9000, buffer=0)
    return [(f.start, f.end, f.strand) for f in A._parse_exonerate_gff("".join(blocks), "x", "p", w)]


equal = [gff(501, 800, 600), gff(2001, 2300, 600, "-"), gff(4001, 4300, 600)]
seen = {tuple(order(p)) for p in itertools.permutations(equal)}
check("equal scores: one order, by place", seen, {((500, 800, 1), (2000, 2300, -1), (4000, 4300, 1))})
for p in itertools.permutations([gff(501, 800, 99), gff(2001, 2300, 600), gff(4001, 4300, 1000)]):
    check("the better score first, read as a number", order(p),
          [(4000, 4300, 1), (2000, 2300, 1), (500, 800, 1)])
check("a score that is not a number", order([gff(501, 800, "."), gff(2001, 2300, 5)]),
      [(2000, 2300, 1), (500, 800, 1)])
check("no alignment", order([]), [])

print("%d checks, %d failed" % (checks, failed))
sys.exit(1 if failed else 0)
