#!/usr/bin/env python3
"""An alignment of the whole gene comes before a fragment, and one gene model is written once.

Engine A sorted the alignments of a gene by identity alone. A reference cut short in its own
record (42 aa of a fern's rpoB, up to the first codon that RNA editing repairs) gave 126 bp at
100%; the 3.2 kb alignment at 71% that contains them was dropped, the fragment then failed the
length filter, and rpoB was absent from 13 of 29 ferns.
Exonerate is replaced by a table here. Run directly: python3 tests/test_whole_before_fragment.py
"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from plastanno.core import finalize as F                    # noqa: E402
from plastanno.core.feature import Feature                  # noqa: E402
from plastanno.identify import engine_a as A                # noqa: E402

checks = failed = 0


def check(what, got, want):
    global checks, failed
    checks += 1
    if got != want:
        failed += 1
        print("FAIL %s: got %r, want %r" % (what, got, want))


GENOME = "A" * 60000
IR = {"LSC": (0, 60000)}
CAT = {"rpoB": {"region": "LSC", "expected_len": 3213}, "chlB": {"region": "LSC"}}
tried = []


def run(refs, table, gene="rpoB", relatives=None, ref_proteins=None):
    """`refs`: (id, aa) in file order; `table`: id -> (start, end, identity) of its alignments."""
    db = Path(tempfile.mkdtemp())
    (db / (gene + ".fasta")).write_text("".join(">%s_%s\n%s\n" % (i, gene, "M" * n)
                                                for i, n in refs))
    del tried[:]

    def exonerate(genome_seq, protein_seq, gene_name, prot_acc, region_start, region_end,
                  genome_len):
        name = prot_acc.rsplit("_" + gene_name, 1)[0]
        tried.append(name)
        return [Feature(gene_name=gene_name, gene_type="CDS", start=s, end=e, strand=1,
                        exons=[(s, e)], engine="A", s_ref=p) for s, e, p in table.get(name, [])]
    A.run_exonerate_region = exonerate
    hits = A.run_exonerate_gene(GENOME, gene, db, IR, CAT, relatives=relatives,
                                ref_proteins=ref_proteins)
    return sorted((h.start, h.end) for h in hits)


WHOLE, PART = (20000, 23200, .71), (22900, 23026, 1.0)
full = [("a", 1070), ("b", 1070)]
check("the whole gene wins over a better matching fragment in it",
      run([("cut", 42)] + full, {"cut": [PART], "a": [WHOLE]}), [(20000, 23200)])
check("whatever the order in the file",
      run(full + [("cut", 42)], {"cut": [PART], "a": [WHOLE]}), [(20000, 23200)])
check("a fragment elsewhere stays", run([("a", 1070)], {"a": [WHOLE, (40000, 40126, 1.0)]}),
      [(20000, 23200), (40000, 40126)])
check("a fragment alone stays", run([("cut", 42)], {"cut": [PART]}), [(22900, 23026)])
check("of two whole alignments the better matching one",
      run(full, {"a": [WHOLE], "b": [(20006, 23200, .90)]}), [(20006, 23200)])
check("of two fragments the better matching one",
      run(full, {"a": [(20000, 20500, .7)], "b": [(20100, 20600, .9)]}), [(20100, 20600)])
check("0.6 of the usual length is whole", run(full, {"a": [(20000, 21929, .7)], "b": [PART[:2] + (1,), (21900, 21960, .99)]}),
      [(20000, 21929), (22900, 23026)])
check("just below 0.6 it is a fragment", run(full, {"a": [(20000, 21926, .7)], "b": [(21900, 21960, .99)]}),
      [(21900, 21960)])
check("a gene without a usual length: identity alone, as before",
      run(full, {"a": [WHOLE], "b": [PART]}, gene="chlB"), [(22900, 23026)])

six = [("cut", 42), ("p1", 1070), ("p2", 1070), ("p3", 1070), ("p4", 1070), ("p5", 1070)]
run(six, {})
check("a reference cut short does not take one of the five places", tried,
      ["cut", "p1", "p2", "p3", "p4", "p5"])
run(six[1:] + [("p6", 1070)], {})
check("five whole references, not six", tried, ["p1", "p2", "p3", "p4", "p5"])
run(six[1:] + [("cut", 42)], {})
check("what follows the fifth is not tried", tried, ["p1", "p2", "p3", "p4", "p5"])
run([("cut", 42), ("p1", 1070), ("cut2", 50), ("p2", 1070)], {})
check("fewer than five: all are tried, in their order", tried, ["cut", "p1", "cut2", "p2"])
run([("p%d" % i, n) for i, n in enumerate((642, 643, 643, 643, 643, 643, 643))], {})
check("the limit is 0.6 of the usual length", tried, ["p0", "p1", "p2", "p3", "p4", "p5"])
run(six, {}, relatives=[{"accession": "p3"}, {"accession": "cut"}])
check("relatives first", tried, ["p3", "cut", "p1", "p2", "p4", "p5"])
run([("p%d" % i, 40) for i in range(7)], {}, gene="chlB")
check("a gene without a usual length: the first five", tried, ["p0", "p1", "p2", "p3", "p4"])


class Rec:
    def __init__(self, i, n):
        self.id, self.seq = i + "_rpoB", "M" * n


run(six, {}, ref_proteins={"rpoB": [Rec("mine", 42)]})
check("the user's own reference stays first, whatever its length", tried[0], "mine")

# ── one gene model, written once ─────────────────────────────────────────────
f = lambda conf, s=100, e=1600, ex=None, st=1, g="chlB", ps=False: Feature(
    gene_name=g, gene_type="CDS", start=s, end=e, strand=st, exons=ex or [(s, e)],
    engine="A", confidence=conf, is_pseudogene=ps)
two = [f(.71), f(.83)]
kept, dropped = F.merge_same_calls(two)
check("the more confident of two equal calls stays", (kept, dropped), ([two[1]], [two[0]]))
check("in either order", F.merge_same_calls(two[::-1])[0], [two[1]])
check("equal confidence: one stays", len(F.merge_same_calls([f(.7), f(.7)])[0]), 1)
check("not a pseudogene over a gene", F.merge_same_calls([f(.9, ps=True), f(.7)])[0][0].is_pseudogene, False)
check("exons not recorded or recorded, the same model",
      len(F.merge_same_calls([f(.7), Feature(gene_name="chlB", gene_type="CDS", start=100, end=1600, strand=1, engine="A")])[0]), 1)
for what, other in (("strand", f(.7, st=-1)), ("end", f(.7, e=1597)), ("gene", f(.7, g="chlN")),
                    ("exons", f(.7, ex=[(100, 500), (900, 1600)])), ("place", f(.7, s=5000, e=6500))):
    check("another %s: both stay" % what, len(F.merge_same_calls([f(.8), other])[0]), 2)
check("same ends, another intron: both stay",
      len(F.merge_same_calls([f(.7, ex=[(100, 500), (900, 1600)]), f(.7, ex=[(100, 600), (900, 1600)])])[0]), 2)
order = [f(.5, s=9000, e=9300), f(.7), f(.6, s=50, e=80)]
check("the order of the others stays", F.merge_same_calls(order)[0], order)

print("%d checks, %d failed" % (checks, failed))
sys.exit(1 if failed else 0)
