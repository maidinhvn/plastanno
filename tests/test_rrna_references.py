#!/usr/bin/env python3
"""Two 23S references with a wrong start are not used; everything else about the choice stays.

Run directly: python3 tests/test_rrna_references.py
"""
import pathlib
import random
import sys
import tempfile
from types import SimpleNamespace
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from plastanno import paths                                                    # noqa: E402
from plastanno.identify import engine_a as A                                   # noqa: E402

n = bad = 0


def check(name, got, want):
    global n, bad
    n += 1
    if got != want:
        bad += 1
        print("  FAIL %s: got %r, expected %r" % (name, got, want))


random.seed(9)
GENOME = "".join(random.choice("ACGT") for _ in range(60000))
LONG, OTHER, GOOD = "NC_034678.1_rrn23", "NC_034915.1_rrn23", "NC_030609.1_rrn23"


def call(hits, gene="rrn23"):
    """hits: (reference, its length, start, end, strand, bit score) -> the genes written, 0-based."""
    text = "".join("%s\t%d\t%d\t%s\t99.0\t%d\t%.1f\t%d\n" % (r, s + 1, e, "plus" if d == 1 else "minus", e - s, b, ln)
                   for r, ln, s, e, d, b in hits)
    with tempfile.TemporaryDirectory() as d:
        db = d + "/x"
        open(db + ".nhr", "w").close()
        keep, A.run_tool = A.run_tool, lambda cmd, **k: SimpleNamespace(stdout=text)
        try:
            return [(f.gene_name, f.start, f.end, f.strand) for f in A.detect_rrna(GENOME, {gene: db})]
        finally:
            A.run_tool = keep


for d in (1, -1):
    # the 159 bases too many lie before the gene: left of it on the plus strand, right on the minus strand
    s, e = (10000 - 159, 12810) if d == 1 else (10000, 12810 + 159)
    good, wrong = (GOOD, 2810, 10000, 12810, d, 5100.0), (LONG, 2969, s, e, d, 5300.0)
    right = [("rrn23", 10000, 12810, d)]
    check("the wrong copy does not decide, strand %d" % d, call([wrong, good]), right)
    check("nor when its record also has the right copy, strand %d" % d,
          call([wrong, (LONG, 2810, 10000, 12810, d, 5090.0), good]), right)
    check("the right copy of the same record still counts, strand %d" % d,
          call([wrong, (LONG, 2810, 10000, 12810, d, 5150.0), (GOOD, 2810, 10003, 12810, d, 5100.0)]), right)
    check("the second wrong reference, strand %d" % d, call([(OTHER, 2968, s, e, d, 5300.0), good]), right)
    check("its right copy still counts, strand %d" % d,
          call([(OTHER, 2968, s, e, d, 5300.0), (OTHER, 2810, 10000, 12810, d, 5100.0)]), right)
    check("a long reference of another genome is used as before, strand %d" % d,
          call([("NC_028155.1_rrn23", 2967, s, e, d, 5300.0), good]), [("rrn23", s, e, d)])
    check("the length must be the wrong one too, strand %d" % d,
          call([(LONG, 2968, s, e, d, 5300.0), good]), [("rrn23", s, e, d)])
    check("and the name whole, strand %d" % d,
          call([("NC_034678.1_rrn16", 2969, s, e, d, 5300.0), good]), [("rrn23", s, e, d)])
    check("both copies of the repeat, strand %d" % d,
          call([wrong, good, (LONG, 2969, 40000 - (159 if d == -1 else 0), 42810 + (159 if d == 1 else 0), -d, 5300.0),
                (GOOD, 2810, 40000, 42810, -d, 5100.0)]), right + [("rrn23", 40000, 42810, -d)])
check("only the wrong copy found: no gene is made from it", call([(LONG, 2969, 9841, 12810, 1, 5300.0)]), [])
check("two entries, no more", sorted(A.RRNA_WRONG_REFERENCES), [(LONG, 2969), (OTHER, 2968)])

# the entries are those of the database, where it is installed
fa = pathlib.Path(paths.db_root()) / "rrna_db" / "rrn23.fasta"
if fa.exists():
    seqs, name = {}, None
    for line in open(fa):
        if line[0] == ">":
            name = line[1:].split()[0]
            seqs.setdefault(name, []).append("")
        else:
            seqs[name][-1] += line.strip().upper()
    starts = [(r, len(q)) for r, v in seqs.items() for q in v if q.startswith("ACTCGTGAACTTAGCCGATA")]
    check("in the database these two, and no others, begin too early", sorted(starts), sorted(A.RRNA_WRONG_REFERENCES))
    for r in (LONG, OTHER):
        short, long_ = sorted(seqs[r], key=len)
        check("%s: the right copy lies inside the wrong one" % r, (len(short), short in long_), (2810, True))
else:
    print("  (database not installed: 3 checks left out)")
print("%d checks, %d failed" % (n, bad))
sys.exit(bool(bad))
