#!/usr/bin/env python3
"""rps12 where the engines give no call that begins with its start codon.

A piece of exon 2 was then taken for exon 1, nothing could be put together, and the gene was lost without a word in
the report: 57 of 1,705 genomes, among them all green algae, whose rps12 is one uninterrupted gene.
Exonerate is replaced by the alignments it gives. Run directly: python3 tests/test_rps12_search.py
"""
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from plastanno.annotate import rps12_search as Z            # noqa: E402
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


PROT = ("MPTIKQLIRNTRQPIRNVTKSPALRGCPQRRGTCTRVYTITPKKPNSALRKVARVRLTSGFEITAYIPGIGHNLQEHSVVLVRGGRVKDLPGVRYHIVRG"
        "TLDAVGVKDRQQGRSKYGVKKPK")
CODE = {"A": "GCT", "R": "CGA", "N": "AAC", "D": "GAC", "C": "TGC", "Q": "CAA", "E": "GAA", "G": "GGA",
        "H": "CAC", "I": "ATC", "L": "CTC", "K": "AAA", "M": "ATG", "F": "TTC", "P": "CCA", "S": "TCC",
        "T": "ACA", "W": "TGG", "Y": "TAC", "V": "GTC"}
CDS = "".join(CODE[c] for c in PROT) + "TAA"
E1, E2, E3 = CDS[:114], CDS[114:346], CDS[346:]
R = random.Random(5)
N = 60000


def rnd(n):
    return "".join(R.choice("ACGT") for _ in range(n)).replace("GT", "GA").replace("AG", "AC")


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


BLOCK = E2 + "GTGCG" + rnd(520) + "CCTAC" + E3
L3 = len(E3)
# the second reference has exon 1 from the wrong strand, as two of the real ones have
WRONG = "IHPSTCSSALRTPPKSGGFRDISDWLSCVSNKLFNSWH" + PROT[38:]
db = Path(tempfile.mkdtemp())
(db / "rps12.fasta").write_text(">a_rps12\n%s\n>b_rps12\n%s\n" % (PROT, WRONG))
REFS = [PROT, WRONG]
STARTS = SC._valid_starts("rps12")
EMPTY = rnd(N)[:N].ljust(N, "C")


def genome(*parts):
    g = list(EMPTY)
    for p, s in parts:
        for k, c in enumerate(s):
            g[(p + k) % N] = c
    return "".join(g)


def run(g, raw, hits=(), ir=None):
    """raw: calls of the engines; hits: what Exonerate gives, wherever it is asked."""
    A.run_exonerate_region = lambda *a, **k: [
        Feature(gene_name="rps12", gene_type="CDS", start=s, end=e, strand=st, exons=[(s, e)], engine="A", s_ref=.9)
        for s, e, st in hits]
    feats = [Feature(gene_name="rps12", gene_type="CDS", start=s, end=e, strand=st, engine="B") for s, e, st in raw]
    feats.append(Feature(gene_name="rps7", gene_type="CDS", start=5, end=95, strand=1, engine="A"))
    out, msg = SC.handle_rps12(feats, g, ir or {"LSC": (0, N)}, str(db))
    check("the other gene is left alone", [f.gene_name for f in out if f.gene_name != "rps12"], ["rps7"])
    return [f for f in out if f.gene_name == "rps12"], msg


def coding(f, g):
    parts = f.exons or [(f.start, f.end)]
    strands = f.exon_strands or [f.strand] * len(parts)
    return "".join((lambda x: x if st == 1 else rc(x))(g[s:e] if s < e else g[s:] + g[:e])
                   for (s, e), st in zip(parts, strands))


def places(fs):
    return sorted(tuple(f.exons) or ((f.start, f.end),) for f in fs)


# ── one uninterrupted gene ───────────────────────────────────────────────────
for low in (False, True):
    g = genome((20000, CDS))
    g = g.lower() if low else g
    fs, msg = run(g, [(20000, 20369, 1)], [(20000, 20345, 1)])
    check("in one piece (lower case %s)" % low, places(fs), [((20000, 20372),)])
    check("  start codon to stop codon", [coding(f, g).upper() for f in fs], [CDS])
    check("  not called trans-spliced", [(f.is_trans_spliced, f.has_intron, f.exons, f.engine) for f in fs],
          [(False, False, [], "B")])
    check("  message", msg, ["rps12: 1 uninterrupted gene(s)"])
g = genome((30000, rc(CDS)))
fs, _ = run(g, [(30003, 30372, -1)])
check("in one piece on the other strand", [(f.start, f.end, f.strand) for f in fs], [(30000, 30372, -1)])
g = genome((N - 100, CDS))
check("in one piece across the origin", Z.find(g, REFS, STARTS)[0], [(N - 100, 272, 1)])
longer = CDS[:114] + "GCTGCTGCT" + CDS[114:]
g = genome((20000, longer))
check("some codons more between the two parts", Z.find(g, REFS, STARTS)[0], [(20000, 20381, 1)])
g = genome((20000, CDS[:114] + "GCTTAAGCT" + CDS[114:]))
check("a stop codon between them: not one gene", Z.find(g, REFS, STARTS)[0], [])

# one base more between them, and the codons of the second part so chosen that no stop codon follows in the frame of
# the first: an open frame over both, but not the frame of the second
from Bio.Data import CodonTable                             # noqa: E402
SYN = {}
for codon, aa in CodonTable.unambiguous_dna_by_id[11].forward_table.items():
    if codon[-1] != "T":                    # so no TAA, TAG or TGA can arise across two codons
        SYN[aa] = codon
shifted = "G" + "".join(SYN[aa] for aa in PROT[38:])
g = genome((20000, CDS[:114] + shifted + "GGTAAC"))
parts = Z.find(g, REFS, STARTS)
check("open, but not in one frame: not one gene", (parts[0], len(parts[1]), len(parts[2])), ([], 1, 1))

# ── exon 1 has no call ───────────────────────────────────────────────────────
P1, P2, P3 = 10000, 25000, 45000
three = lambda p: ((P1, P1 + 114), (p, p + 232), (p + 762, p + 762 + L3))
back = lambda p: ((P1, P1 + 114), (p + 762 + L3 - 232, p + 762 + L3), (p, p + L3))
g = genome((P1, E1), (P2, BLOCK), (P3, rc(BLOCK)))
end3 = P3 + len(BLOCK)
fs, msg = run(g, [(P2 - 33, P2 + 240, 1), (end3 - 240, end3 + 33, -1)], [(P2, P2 + 299, 1), (end3 - 299, end3, -1)])
check("exon 1 found without a call, one gene for each copy", places(fs), sorted([three(P2), back(P3)]))
check("  both give the protein", [coding(f, g) for f in fs], [CDS, CDS])
check("  trans-spliced, engine of the calls", [(f.is_trans_spliced, f.engine, f.exon_strands) for f in fs],
      [(True, "B", [1, 1, 1]), (True, "B", [1, -1, -1])])
check("  message", msg, ["rps12: reconstructed 2 trans-spliced copy(ies)"])
g = genome((P1, E1), (P2, BLOCK), (P3, BLOCK))
fs, _ = run(g, [(P2 - 33, P2 + 240, 1), (P3 - 33, P3 + 240, 1)])
check("the repeat in the same direction: both copies", places(fs), [three(P2), three(P3)])
g = genome((P1, E1), (P3, BLOCK), (50000, rc(E1)))
fs, _ = run(g, [(P3 - 33, P3 + 240, 1)])
check("two copies of exon 1, one of the rest", places(fs), sorted([three(P3), ((50000, 50114),) + three(P3)[1:]]))
g = genome((P1, E1), (50000, rc(E1)), (P2, BLOCK), (P3, rc(BLOCK)))
fs, _ = run(g, [(P2 - 33, P2 + 240, 1)])
check("two copies of both: two genes, not four", places(fs), sorted([three(P2), back(P3)]))
g = genome((P1, E1), (P1 + 800, E1), (P3, BLOCK))
fs, _ = run(g, [(P3 - 33, P3 + 240, 1)])
check("exon 1 twice in a row: one gene, with the first", places(fs), [three(P3)])
g = genome((P1, E1), (P1 + 800, E1), (P3, BLOCK))
fs, _ = run(g, [(P3 - 33, P3 + 240, 1)], ir={"LSC": (P1 + 500, P1 + 400)})
check("  the first from the start of the large single copy", places(fs),
      [((P1 + 800, P1 + 914),) + three(P3)[1:]])
# exons 2 and 3 in one piece, and behind them a second end that fits as well, but no group II donor
joined = E2 + E3
donor = joined.rindex("GT")
again = joined + rnd(150) + "CCTAC" + joined[donor:]
check("(the second end is as long as an exon 3 can be)", 9 <= len(joined) - donor < 45, True)
g = genome((P1, E1), (P3, again))
fs, _ = run(g, [(P3 - 33, P3 + 240, 1)])
check("of two equal ones, that without an intron", places(fs), [((P1, P1 + 114), (P3, P3 + 232 + L3))])
g = genome((N - 60, E1), (P2, BLOCK))
check("exon 1 across the origin", Z.find(g, REFS, STARTS)[1], [(N - 60, 54, 1)])
fs, _ = run(g, [(P2 - 33, P2 + 240, 1)])
check("  the protein", [coding(f, g) for f in fs], [CDS])

# ── the start codon ──────────────────────────────────────────────────────────
ahead = "ATGTCC" + E1[3:]                   # Met, one codon more, then residue 2
g = genome((P1, ahead), (P2, BLOCK))
check("one codon more after the start codon", Z.find(g, REFS, STARTS)[1], [(P1, P1 + 117, 1)])
g = genome((P1, "GTG" + E1[3:]))
check("GTG in the place of ATG", Z.find(g, REFS, STARTS)[1], [(P1, P1 + 114, 1)])
g = genome((P1, "GTGTCC" + E1[3:]))
check("GTG farther up is not taken", Z.find(g, REFS, STARTS)[1], [])
g = genome((P1, "ATGTAATCC" + E1[3:]))
check("a stop codon after the ATG", Z.find(g, REFS, STARTS)[1], [])
g = genome((P1, "ATG" + "TCC" * 9 + E1[3:]))
check("an ATG nine codons before", Z.find(g, REFS, STARTS)[1], [])

# ── what must not be found ───────────────────────────────────────────────────
check("nothing in a genome without it", Z.find(EMPTY, REFS, STARTS), ([], [], []))
g = genome((P1, rc(E1)))
check("exon 1 lies on the minus strand only", Z.find(g, REFS, STARTS)[1], [(P1, P1 + 114, -1)])
wrong = "ATG" + "".join(CODE[c] for c in WRONG[1:38])
check("the reference read from the wrong strand finds nothing", Z.find(genome((P1, wrong)), REFS, STARTS)[1], [])
broken = E1[:60] + "TAA" + E1[63:]
check("a stop codon inside exon 1", Z.find(genome((P1, broken)), REFS, STARTS)[1], [])
part = "ATG" + E1[3:3 + 63] + "".join(R.choice(("GAT", "TGG")) for _ in range(16))
check("21 of 37 residues are too few", Z.find(genome((P1, part)), REFS, STARTS)[1], [])
part = "ATG" + E1[3:3 + 66] + "".join(R.choice(("GAT", "TGG")) for _ in range(15))
check("22 are enough", Z.find(genome((P1, part)), REFS, STARTS)[1], [(P1, P1 + 114, 1)])
check("a very short sequence", Z.find("ACGT" * 20, REFS, STARTS), ([], [], []))
check("N in the sequence", Z.find(genome((P1, E1), (P2, "N" * 500)), REFS, STARTS)[1], [(P1, P1 + 114, 1)])

g = genome((P2, BLOCK))
fs, msg = run(g, [(P2 - 33, P2 + 240, 1)], [(P2, P2 + 299, 1)])
check("exon 1 is not there: nothing is written", fs, [])
check("  and the message says so, with the place", msg,
      ["rps12 is not in the output: pieces of the gene were found (24968-25240 +) but could not be put together. "
       "Look at these places by hand."])
check("  which the pipeline copies to the report",
      "if change.startswith(RPS12_ABSENT):\n            run_warnings.append(change)"
      in (ROOT / "plastanno/pipeline.py").read_text(), True)

# ── the usual way comes first ────────────────────────────────────────────────
g = genome((P1, E1), (P2, BLOCK))
find, Z.find = Z.find, None                 # calling it would fail
fs, _ = run(g, [(P1, P1 + 114, 1)], [(P2, P2 + 299, 1)])
check("a call of exon 1 is there: the search is not used", places(fs), [three(P2)])
Z.find = find

print("%d checks, %d failed" % (checks, failed))
sys.exit(1 if failed else 0)
