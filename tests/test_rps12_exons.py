#!/usr/bin/env python3
"""rps12 in genomes where its exons do not lie as usual (exon 1 in the LSC, exons 2 and 3 in the repeat).

* Without an inverted repeat all three exons can lie on one strand. Exonerate joins them over up to
  100 kb; the alignment overlaps exon 1 and was thrown away whole: no rps12 in many gymnosperms.
* Exon 1 inside an expanded repeat, or exons 2 and 3 outside it: no rps12 either.
* Where the second intron is lost, an "exon 3" of 9 to 24 bp was written 300 to 800 bp away.
Exonerate is replaced by the alignments it gives. Run directly: python3 tests/test_rps12_exons.py
"""
import random
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from plastanno.annotate import special_cases as SC          # noqa: E402
from plastanno.core.feature import Feature                  # noqa: E402
from plastanno.identify import engine_a as A                # noqa: E402

checks = failed = 0


def check(what, got, want):
    global checks, failed
    checks += 1
    if got != want:
        failed += 1
        print("FAIL %s: got %r, want %r" % (what, got, want))


# rps12: 38 codons in exon 1, 232 bp in exon 2, 26 bp in exon 3
PROT = ("MPTIKQLIRNTRQPIRNVTKSPALRGCPQRRGTCTRVYTITPKKPNSALRKVARVRLTSGFEITAYIPGIGHNLQEHSVVLVRGGRVKDLPGVRYHIVRG"
        "TLDAVGVKDRQQGRSKYGVKKPK")
CODE = {"A": "GCT", "R": "CGA", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAA", "E": "GAA", "G": "GGA",
        "H": "CAC", "I": "ATC", "L": "CTC", "K": "AAA", "M": "ATG", "F": "TTC", "P": "CCA", "S": "TCC",
        "T": "ACA", "W": "TGG", "Y": "TAC", "V": "GTC"}
CDS = "".join(CODE[c] for c in PROT) + "TAA"
E1, E2, E3 = CDS[:114], CDS[114:346], CDS[346:]
R = random.Random(3)


def rnd(n):
    return "".join(R.choice("ACGT") for _ in range(n)).replace("GT", "GA").replace("AG", "AC")


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


INTRON = "GTGCG" + rnd(520) + "CCTAC"
BLOCK = E2 + INTRON + E3                 # exons 2 and 3 with their intron
JOINED = E2 + E3                         # the intron is lost
db = Path(tempfile.mkdtemp())
(db / "rps12.fasta").write_text(">a_rps12\n%s\n>b_rps12\n%s\n" % (PROT, PROT))


def run(parts, table, ir, raw):
    """parts: (position, sequence) written into a random genome; table: region -> alignments."""
    g = list(rnd(90000))
    for p, s in parts:
        g[p:p + len(s)] = s
    g = "".join(g)
    seen = []

    def exonerate(genome_seq, protein_seq, gene_name, prot_acc, s, e, genome_len=None, **kw):
        seen.append((s, e))
        return [Feature(gene_name="rps12", gene_type="CDS", start=x[0][0], end=x[-1][1], strand=st,
                        exons=list(x), engine="A", s_ref=q[0] if q else .9)
                for x, st, *q in table.get((s, e), [])]
    A.run_exonerate_region = exonerate
    feats = [Feature(gene_name="rps12", gene_type="CDS", start=s, end=e, strand=st, engine="A",
                     exons=[(s, e)]) for s, e, st in raw]
    out, msg = SC.handle_rps12(feats, g, ir, str(db))
    return sorted(sorted(f.exons) for f in out if f.is_trans_spliced), g, seen, out


def coding(f, g):
    return "".join(g[s:e] if st == 1 else rc(g[s:e])
                   for (s, e), st in zip(f.exons, f.exon_strands))


N = 90000
ALL = {"LSC": (0, N)}
P1, P2 = 10000, 70000
L3 = len(E3)
WANT = [[(P1, P1 + 114), (P2, P2 + 232), (P2 + 762, P2 + 762 + L3)]]
for off, what in ((0, "between codons"), (1, "1 bp into the next codon"), (2, "2 bp into it")):
    # drawn `off` bases late: exon 1 has them, and exon 2 begins as much later
    joined = [(P1, P1 + 114 + off), (P2 + off, P2 + 299)]
    got, g, seen, out = run([(P1, E1), (P2, BLOCK)], {(0, N): [(joined, 1)]}, ALL,
                            [(P1, P2 + 755, 1)])
    check("no repeat, all exons on one strand, junction %s" % what, got, WANT)
    check("the protein, junction %s" % what, [coding(f, g) for f in out], [CDS])
    turned = [(N - e, N - s) for s, e in joined][::-1]
    got, g, seen, out = run([(N - P2 - len(BLOCK), rc(BLOCK)), (N - P1 - 114, rc(E1))],
                            {(0, N): [(turned, -1)]}, ALL, [(N - P1 - 114, N - P1, -1)])
    check("the same on the other strand, junction %s" % what, got,
          [sorted((N - e, N - s) for s, e in WANT[0])])

got, g, seen, out = run([(P1, E1), (P2, BLOCK)],
                        {(0, N): [([(P1, P1 + 114)], 1), ([(P2, P2 + 299)], 1)]},
                        ALL, [(P1, P1 + 114, 1)])
check("no repeat, two alignments: as before, one search", (got, len(seen)), (WANT, 1))

IR = {"LSC": (0, 60000), "IRb": (60000, 70000), "SSC": (70000, 80000), "IRa": (80000, 90000)}
two = {(60000, 70000): [([(62000, 62299)], 1)],
       (80000, 90000): [([(88000 - 299, 88000)], -1)]}
got, g, seen, out = run([(P1, E1), (62000, BLOCK), (88000 - len(BLOCK), rc(BLOCK))], two, IR,
                        [(P1, P1 + 114, 1)])
check("the usual place: two copies, no search of the whole genome", (len(got), len(seen)), (2, 2))
check("both hold exon 1", [(P1, P1 + 114) in x for x in got], [True, True])
check("both give the protein", [coding(f, g) for f in out], [CDS, CDS])

got, g, seen, out = run([(P1, E1), (40000, BLOCK)],
                        {(0, N): [([(P1, P1 + 116), (40002, 40299)], 1)]}, IR,
                        [(P1, P1 + 114, 1)])
check("exons 2 and 3 outside the repeat", got,
      [[(P1, P1 + 114), (40000, 40232), (40762, 40762 + L3)]])

got, g, seen, out = run([(66000, E1), (62000, BLOCK)],
                        {(60000, 70000): [([(62000, 62299)], 1)]}, IR,
                        [(66000, 66114, 1), (62000, 62299, 1)])
check("exon 1 inside the repeat", got,
      [[(62000, 62232), (62762, 62762 + L3), (66000, 66114)]])

got, g, seen, out = run([(62000, BLOCK)], two, IR, [(62000, 62299, 1)])
check("no exon 1 at all: nothing is written", (got, out), ([], []))

# ── the second intron is lost ────────────────────────────────────────────────
one = {(60000, 70000): [([(62000, 62258)], 1)]}
for tail, what in (("", "nothing like an exon 3 near"),
                   ("CCTGTCC" + rnd(150) + "CCTACCCTAA" + rnd(40), "a chance exon 3 behind it")):
    got, g, seen, out = run([(P1, E1), (62000, JOINED + tail)], one, IR, [(P1, P1 + 114, 1)])
    check("intron lost, %s: two exons" % what, got,
          [[(P1, P1 + 114), (62000, 62000 + len(JOINED))]])
    check("and the whole protein (%s)" % what, [coding(f, g) for f in out], [CDS])

# an intron whose first codons happen to go on like the protein, up to a stop codon: a better fit
# than exon 3, but the group II donor says that the intron is there
like = "GTGCG" + "".join(CODE[c] for c in PROT[-6:]) + "TAA" + rnd(480) + "CCTAC"
odd3 = E3[:5] + 6 * CODE["A"] + "TAA"
got, g, seen, out = run([(P1, E1), (62000, E2 + like + odd3)], one, IR, [(P1, P1 + 114, 1)])
check("a group II donor: the intron is real", got and (len(got[0]), got[0][1]), (3, (62000, 62232)))

# ── three identical copies of exons 2 and 3 ──────────────────────────────────
# Exonerate reads 2 kb beside the repeat and finds the third one there; the order of the two is
# not the same in every run. The copy inside the repeat is taken.
for turned in (False, True):
    near = [([(59000, 59299)], 1), ([(62000, 62299)], 1)]
    got, g, seen, out = run([(P1, E1), (59000, BLOCK), (62000, BLOCK), (88000 - len(BLOCK), rc(BLOCK))],
                            {(60000, 70000): near[::-1] if turned else near, (80000, 90000): two[(80000, 90000)]},
                            IR, [(P1, P1 + 114, 1)])
    check("a copy just outside the repeat, order %d" % turned, [x[1] for x in got],
          [(62000, 62232), (88000 - len(BLOCK), 88000 - len(BLOCK) + L3)])

got, g, seen, out = run([(P1, E1), (59000, BLOCK), (62000, BLOCK)],
                        {(60000, 70000): [([(62000, 62299)], 1, .8), ([(59000, 59299)], 1, .9)]},
                        IR, [(P1, P1 + 114, 1)])
check("the one outside fits better: it is taken", [x[1] for x in got], [(59000, 59232)])

print("%d checks, %d failed" % (checks, failed))
sys.exit(1 if failed else 0)
