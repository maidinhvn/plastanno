"""The review flag of every gene, from what related plastomes have.

It used to follow a score of how well the two engines agreed, set before the ends were refined.
Measured against GenBank that score said nothing: genes flagged HIGH had their ends as in GenBank no
more often than genes flagged MEDIUM. What does tell is whether related plastomes have the gene end
at the same place (annotate/relatives.py), looked up after the last coordinate has been set.

  HIGH          every end is where at least 90 % of the related plastomes have it
  MEDIUM        an end is where 50-90 % have it, or too few related plastomes can tell
  NEEDS_REVIEW  an end is where fewer than half have it, or most of them have another number of
                exons, or NCBI's validator would reject the CDS

Some ends lead to MEDIUM at most: the stop of a CDS, which follows from its frame; the starts of
ndhB, psbC and ndhD, which are known from experiments and differ from most records; an intron that
begins with GTGYG where the relatives' begins within three bases of it (sequenced RNA sides with the
motif); and an end of a tRNA or rRNA that half of the relatives have within three bases.
"""
import re

from ..annotate.settle_ends import LEAST, known_start
from .finalize import SUBMIT

HIGH, MEDIUM = 0.9, 0.5
NEAR = 3
NOTE = "[support] "
FLAGS = ("NEEDS_REVIEW", "MEDIUM", "HIGH")


def _where(kind, j, count):
    if j == 0:
        return "start" if kind == "CDS" else "5' end"
    if j == 2 * count - 1:
        return "stop" if kind == "CDS" else "3' end"
    return ("end of exon %d" if j % 2 else "start of exon %d") % (j // 2 + 1)


def judge(kind, name, count, told):
    """(0, 1 or 2 for the three flags, smallest share of relatives at an end or None, [reason]).

    `count` is the number of exons, `told` what relatives.support returned."""
    if not told or told["relatives"] < LEAST:
        return 1, None, ["fewer than %d related plastomes in the table have this gene" % LEAST]
    share = told["exons"][count] / sum(told["exons"].values())
    if share < MEDIUM:
        most, k = told["exons"].most_common(1)[0]
        return 0, share, ["%d exon(s), but %d of %d related plastomes have %d"
                          % (count, k, sum(told["exons"].values()), most)]
    level, least, why = 2, 1.0, []
    for j, votes in enumerate(told["ends"]):
        found = {o: k for o, k in votes.items() if o is not None}
        total, what = sum(found.values()), _where(kind, j, count)
        if total < LEAST:
            level = min(level, 1)
            why.append("%s: not found in enough related plastomes" % what)
            continue
        here = found.get(0, 0) / total
        near = sum(k for o, k in found.items() if abs(o) <= NEAR) >= MEDIUM * total
        lenient = near if kind != "CDS" else j == 2 * count - 1 or (
            known_start(name, told["begins"]) if j == 0 else near and told["group II"][(j - 1) // 2])
        least = min(least, max(here, MEDIUM) if lenient else here)
        if here >= HIGH:
            continue
        level = min(level, 1 if here >= MEDIUM or lenient else 0)
        o, k = max(((o, k) for o, k in found.items() if o), key=lambda x: (x[1], -abs(x[0])))
        why.append("%s: here in %d of %d related plastomes, %d bp %sstream in %d"
                   % (what, found.get(0, 0), total, abs(o), "down" if o > 0 else "up", k))
    return level, least, why


def set_flags(annotations, told_of, count_exons):
    """Set flag, confidence and the reason on every feature. Runs last: after submission_check, and
    after nothing that moves a coordinate. `count_exons`: feature -> number of exons.

    The confidence is the smallest share of related plastomes at an end of the gene, held within
    the range of the flag: from 0.9 for HIGH, from 0.5 for MEDIUM, below 0.5 for NEEDS_REVIEW."""
    for a in annotations:
        a.notes = [n for n in a.notes if not str(n).startswith(NOTE)]
        if a.is_pseudogene:
            continue
        level, share, why = judge(a.gene_type, a.gene_name, count_exons(a), told_of.get(id(a)))
        if share is None and a.flag == "NEEDS_REVIEW":
            level = 0
        fails = a.orf_incomplete or a.geometry_invalid or \
            any(str(n).startswith(SUBMIT) and "would fail NCBI validation" in str(n) for n in a.notes)
        if fails:
            level = 0
        elif level:                              # a repaired end is judged like any other end
            a.notes = [n for n in a.notes if not str(n).startswith(SUBMIT)]
        a.notes = [re.sub(r"; flag lowered from \w+$", "", n) if str(n).startswith(SUBMIT) else n for n in a.notes]
        share = 0.5 if share is None else share
        a.confidence = max(share, HIGH) if level == 2 else min(max(share, MEDIUM), 0.89) if level else min(share, 0.49)
        a.flag = FLAGS[level]
        if why and level < 2:
            a.notes.append(NOTE + "; ".join(why))
    return annotations
