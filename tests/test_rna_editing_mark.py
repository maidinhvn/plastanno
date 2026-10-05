#!/usr/bin/env python3
"""The RNA-editing mark belongs on ACG starts, not on GTG starts.

3.1.0 set `rna_edited_start` for any codon of SPECIAL_START_CODONS, so
/exception="RNA editing" and the feature table's transl_except were also written on
GTG starts (rps19, ycf1, ndhD), which genetic code 11 reads as starts without editing.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plastanno.core.finalize import start_needs_editing, TABLE11_STARTS   # noqa: E402
from plastanno.core.reconcile import SPECIAL_START_CODONS                  # noqa: E402

RUN, FAIL = [0], []


def check(label, got, want):
    RUN[0] += 1
    ok = got == want
    print("  %s %s" % ("ok  " if ok else "FAIL", label))
    if not ok:
        FAIL.append("%s: got %r want %r" % (label, got, want))


print("ACG starts of the listed genes are marked")
for g in ("psbL", "ndhD", "rpl2", "ycf1"):
    check("%s ACG" % g, start_needs_editing(g, "ACG"), True)
check("lower case is read the same", start_needs_editing("psbL", "acg"), True)

print("\nGTG starts are not")
for g in ("rps19", "ycf1", "ndhD", "rps12"):
    check("%s GTG" % g, start_needs_editing(g, "GTG"), False)

print("\nnothing else is")
check("ATG", start_needs_editing("psbL", "ATG"), False)
check("ACG in a gene that is not listed", start_needs_editing("rbcL", "ACG"), False)
check("an empty codon", start_needs_editing("psbL", ""), False)

print("\nthe rule over the whole table: marked exactly when the codon is not a table-11 start")
for g, codons in SPECIAL_START_CODONS.items():
    for c in codons:
        check("%s %s" % (g, c), start_needs_editing(g, c), c not in TABLE11_STARTS)

print("\n%d checks, %d failed" % (RUN[0], len(FAIL)))
for f in FAIL:
    print("  " + f)
sys.exit(1 if FAIL else 0)
