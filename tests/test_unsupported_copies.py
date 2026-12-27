#!/usr/bin/env python3
"""A gene that Engine B supports is not written a second time from Engine A alone.

In 3.2.0 about one genome in ten carried a second psbM, petL or psaI, a chance match of a
short protein tens of kb from the gene. The rule of `_select` against weak copies asks for
an "AB" copy, a label the pooled path gives to no CDS, so it never fired.
"""
import os, random, sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from plastanno.core.feature import Feature                    # noqa: E402
from plastanno.core import reconcile as RC                    # noqa: E402

FAIL, RUN = [], [0]


def check(label, got, want):
    RUN[0] += 1
    ok = got == want
    print("  %-72s %s" % (label, "ok" if ok else "FAIL got=%r want=%r" % (got, want)))
    if not ok:
        FAIL.append(label)


IR = {"LSC": (0, 6000), "IRb": (6000, 8000), "SSC": (8000, 9000), "IRa": (9000, 11000)}
L = 11000


def F(name, s, e, engine, ref_only=False, flag="MEDIUM", kind="CDS", exons=None, note=None):
    f = Feature(gene_name=name, gene_type=kind, start=s, end=e, strand=1, engine=engine)
    f.exons = exons or [(s, e)]
    f.flag = flag
    f.notes.append(note or (RC.REF_ONLY_NOTE if ref_only else "pooled: model-only"))
    return f


def names(feats):
    return sorted((f.gene_name, f.start) for f in feats)


def run(*feats, ir=IR):
    return names(RC.drop_unsupported_copies(list(feats), ir, L))


print("--- the rule alone ---")
real = F("psbM", 1000, 1105, "B")
extra = F("psbM", 4000, 4093, "A", ref_only=True)
check("second copy from Engine A alone is dropped", run(real, extra), [("psbM", 1000)])
check("  ... whichever comes first in the list", run(extra, real), [("psbM", 1000)])
check("  ... also when NEEDS_REVIEW",
      run(real, F("psbM", 4000, 4093, "A", True, "NEEDS_REVIEW")), [("psbM", 1000)])
pair = F("psbM", 1000, 1105, "A", note="pooled: engine A model kept (orf A=1.00 B=0.75)")
check("a pair in which Engine A's ends were kept also counts as support", run(pair, extra), [("psbM", 1000)])
check("the only copy of a gene stays", run(extra), [("psbM", 4000)])
check("another gene's copy is no support", run(F("petL", 1000, 1096, "B"), extra), [("petL", 1000), ("psbM", 4000)])
check("two copies of Engine A alone both stay: nothing supports either",
      run(F("psbM", 1000, 1105, "A", True), extra), [("psbM", 1000), ("psbM", 4000)])
check("two copies of Engine B both stay", run(real, F("psbM", 4000, 4093, "B")), [("psbM", 1000), ("psbM", 4000)])
check("a HIGH copy stays (psbN of PX999232.1)",
      run(F("psbN", 1000, 1105, "B"), F("psbN", 4000, 4132, "A", True, "HIGH")), [("psbN", 1000), ("psbN", 4000)])
check("a copy inside IRa stays", run(real, F("psbM", 9500, 9605, "A", True)), [("psbM", 1000), ("psbM", 9500)])
check("a copy that reaches 5 bp into IRb stays", run(real, F("psbM", 5900, 6005, "A", True)), [("psbM", 1000), ("psbM", 5900)])
check("a copy that ends where IRb begins is outside it", run(real, F("psbM", 5895, 6000, "A", True)), [("psbM", 1000)])
check("a copy across the origin that touches IRa stays",
      run(real, F("psbM", 10950, 50, "A", True, exons=[(10950, 11000), (0, 50)])), [("psbM", 1000), ("psbM", 10950)])
check("an intron over the repeat is not a copy in the repeat",
      run(real, F("psbM", 5000, 8500, "A", True, exons=[(5000, 5050), (8450, 8500)])), [("psbM", 1000)])
check("ycf1 is left to its own step", run(F("ycf1", 1000, 2000, "B"), F("ycf1", 8100, 8900, "A", True)), [("ycf1", 1000), ("ycf1", 8100)])
check("rps12 is left to its own step", run(F("rps12", 1000, 1114, "B"), F("rps12", 4000, 4240, "A", True)), [("rps12", 1000), ("rps12", 4000)])
check("only CDS", run(F("trnM-CAU", 1000, 1073, "B", kind="tRNA"), F("trnM-CAU", 4000, 4073, "A", True, kind="tRNA")),
      [("trnM-CAU", 1000), ("trnM-CAU", 4000)])
check("a tRNA of the same name is no support for a CDS",
      run(F("psbM", 1000, 1105, "B", kind="tRNA"), extra), [("psbM", 1000), ("psbM", 4000)])
check("genome without an inverted repeat: the rule applies", run(real, extra, ir={"LSC": (0, L)}), [("psbM", 1000)])
check("regions not given: nothing changes", run(real, extra, ir=None), [("psbM", 1000), ("psbM", 4000)])
check("a CDS is no reason to drop a tRNA of the same name",
      run(real, F("psbM", 4000, 4093, "A", True, kind="tRNA")), [("psbM", 1000), ("psbM", 4000)])

print("--- through reconcile_pooled ---")
rng = random.Random(3)
g = list("".join(rng.choice("ACG") for _ in range(L)))


def put(pos, codons, start="ATG"):
    s = start + "GCT" * (codons - 2) + "TAA"
    g[pos:pos + len(s)] = list(s)
    return pos, pos + len(s)


b_at, a_at, lone = put(1000, 35), put(4000, 31), put(5000, 32)
G = "".join(g)
CAT = {"psbM": {"expected_len": 105, "n_exons": 1}, "petL": {"expected_len": 96, "n_exons": 1}}


def eng(name, at, engine):
    f = Feature(gene_name=name, gene_type="CDS", start=at[0], end=at[1], strand=1, engine=engine,
                **({"s_ref": 0.2} if engine == "A" else {"s_model": 0.6}))
    f.exons = [at]
    return f


out = RC.reconcile_pooled([eng("psbM", b_at, "A"), eng("psbM", a_at, "A"), eng("petL", lone, "A")],
                          [eng("psbM", b_at, "B")], G, CAT, ir_boundaries=IR)
check("fixture: the extra call is not HIGH",
      next(f for f in RC.reconcile_pooled([eng("psbM", a_at, "A")], [], G, CAT, ir_boundaries=IR)).flag != "HIGH", True)
check("one psbM, at the place both engines found", [x for x in names(out) if x[0] == "psbM"], [("psbM", 1000)])
check("petL, found by Engine A alone, is still rescued", [x for x in names(out) if x[0] == "petL"], [("petL", 5000)])

print("\n%d checks, %d failed" % (RUN[0], len(FAIL)))
sys.exit(1 if FAIL else 0)
