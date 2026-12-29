"""The last step that may change a CDS or an rRNA: the ends that related plastomes have.

The evidence is the table of gene ends of annotate/relatives.py. A published end is no proof, so
nothing is done unless nearly all of the related plastomes agree and the gene is sound afterwards.
Three things are done, in this order:

  settle   an end is moved to where the relatives have it:
             start   to ATG or ACG; to GTG only from a codon that starts nothing;
             intron  but an intron that begins with GTGYG, as group II introns do, is not made to
                     begin with anything else (where published introns are a base or two off,
                     sequenced RNA sides with the motif);
             stop    to a stop codon;
  rebuild  a CDS whose number of exons is not the relatives' is placed again from their ends;
  missing  a CDS that most relatives have and this annotation lacks is looked for.

Not touched: tRNA, whose ends follow from the fold, and the starts of ndhB, psbC and ndhD, which
are known from experiments. None of the three is done in lycophytes: the table has ten of them, so
most of the 20 nearest are other plants, and the ends of rRNA genes got worse in Selaginella.

A sound CDS has a start codon, a stop codon and an open reading frame between them. Ferns and
hornworts are the exception. RNA editing changes U to C there, so a stop codon in the genome may
code for glutamine or arginine, and C to U may make the last codon a stop codon. Whether a genome
is one of these is read from its relatives (relatives.edits_stops).
"""
import re
from collections import Counter

import numpy as np

from ..core import coords as _coords
from . import relatives as R

SHARE = 0.8                      # of the relatives whose end was found
SHARE_RRNA = 0.9
SHARE_EDITED = 0.7               # the same in ferns and hornworts
LEAST = 5                        # so many must have been found
EDITED = 0.04                    # of the codons may be edited stop codons (published ferns: 99 % below 0.025)
LIKE = (0.7, 1.3)                # length of a gene, in lengths of the relatives' gene
SURE = 24 / 36                   # identity of a window looked for in a whole genome
HAVE_IT = 0.5                    # of the relatives must have a gene for it to be missed
AROUND = 3000                    # bases on both sides in which a gene is built again
REACH_EDITED = 1500              # a CDS cut at an edited stop codon may lack half of its length
STOPS = ("TAA", "TAG", "TGA")
MADE_STOPS = ("CAA", "CAG", "CGA")            # C to U makes them stop codons
STARTS = ("ATG", "GTG", "ACG")
KNOWN_STARTS = ("ndhb", "psbc")               # see special_cases._KNOWN_START
NOT_SOUGHT = ("ycf15", "ycf68")               # not coding, or disputed; nor any orf
TOO_FEW = ("Lycopodiales", "Selaginellales", "Isoetales")      # orders with few plastomes in the table
NOTE = "[relatives] "


def known_start(name, codon):
    """ndhB and psbC, which special_cases.settle_start has set, and the ACG of ndhD, which is
    edited to AUG in every flowering plant looked at."""
    return name.lower() in KNOWN_STARTS or (name.lower() == "ndhd" and codon == "ACG")


def too_few(ranked, table=None):
    """Is the nearest plastome of an order that the table has too few of?"""
    return bool(ranked) and (table or R.panel()).genomes[ranked[0][0]][4] in TOO_FEW


def spliced(parts, seq):
    out = []
    for s, e, d in parts:
        x = R.circular(seq, s, e)
        out.append(x if d == 1 else x.translate(R._COMP)[::-1])
    return "".join(out)


def moved(parts, shift):
    """parts with boundary j moved shift[j] bases downstream, or None when an exon vanishes."""
    out = []
    for i, (s, e, d) in enumerate(parts):
        a, b = shift.get(2 * i, 0), shift.get(2 * i + 1, 0)
        s, e = (s + a, e + b) if d == 1 else (s - b, e - a)
        if e - s < 1:
            return None
        out.append((s, e, d))
    return out


def sound(parts, seq, edited):
    """The number of faults of a reading frame; 0 is a complete CDS."""
    x = spliced(parts, seq)
    codons = [x[i:i + 3] for i in range(0, len(x) - 2, 3)]
    inner = sum(c in STOPS for c in codons[:-1])
    if edited and inner <= max(2, EDITED * len(codons)):
        inner = 0
    last = codons[-1] in STOPS or (edited and codons[-1] in MADE_STOPS)
    return (len(x) % 3 != 0) + (codons[0] not in STARTS) + inner + (not last)


def alike(length, usual):
    return LIKE[0] * usual <= length <= LIKE[1] * usual


def agreed(votes, share=SHARE):
    """The offset at which nearly all relatives have this end, or None."""
    found = Counter({k: v for k, v in votes.items() if k is not None})
    total = sum(found.values())
    if total < LEAST:
        return None
    offset, n = found.most_common(1)[0]
    return offset if n >= share * total else None


def settle(gene, seq, told, edited=False):
    """(parts, [(boundary, offset, votes for it, relatives placed)]) -- unchanged parts and [] when
    nothing is to be moved. `told` is what relatives.support said about this gene."""
    kind, name, parts = gene
    if kind == "tRNA" or not told or 2 * told["exons"][len(parts)] <= sum(told["exons"].values()):
        return parts, []
    votes = [agreed(c, SHARE_RRNA if kind == "rRNA" else SHARE_EDITED if edited else SHARE) for c in told["ends"]]
    want = {j: o for j, o in enumerate(votes) if o}
    last = 2 * len(parts) - 1
    if kind == "CDS":
        if known_start(name, told["begins"]) and not edited:
            want.pop(0, None)
        if 0 in want and not edited:                     # GTG is not preferred to ATG or ACG
            old, new = (R.window(seq, p, d, 1)[R.OUT:R.OUT + 3] for p, d in
                        ((parts_at + o * way, way) for parts_at, way, _ in R.boundaries(parts)[:1] for o in (0, want[0])))
            if new == "GTG" and old in STARTS:
                want.pop(0)
        for j in range(1, last, 2):                                  # both ends of an intron or none
            if j not in want and j + 1 not in want:
                continue
            both = votes[j:j + 2]
            pos, d, _ = R.boundaries(parts)[j]
            if None in both or (R.group_ii(seq, pos, d) and not R.group_ii(seq, pos + both[0] * d, d)):
                want.pop(j, None); want.pop(j + 1, None)
    if not want:
        return parts, []
    if kind == "CDS":
        now = sound(parts, seq, edited)
        inner = {j: o for j, o in want.items() if 0 < j < last}
        ends = {j: o for j, o in want.items() if j in (0, last)}
        best = None
        for trial in (want, {**inner, **{j: o for j, o in ends.items() if j == 0}},
                      {**inner, **{j: o for j, o in ends.items() if j == last}}, inner, ends,
                      {j: o for j, o in ends.items() if j == 0}, {j: o for j, o in ends.items() if j == last}):
            new = moved(parts, trial) if trial else None
            if new is None or not alike(sum(e - s for s, e, _ in new), told["length"]):
                continue
            faults = sound(new, seq, edited)
            if faults == 0 or faults < now:
                best = trial, new
                break
        if best is None:
            return parts, []
        want, new = best
    else:
        new = moved(parts, want)
        if new is None:
            return parts, []
    found = [sum(v for k, v in c.items() if k is not None) for c in told["ends"]]
    return new, [(j, o, told["ends"][j][o], found[j]) for j, o in sorted(want.items())]


def place(rows, name, seq, edited=False, region=None, table=None):
    """The CDS `name` where the relatives `rows` of the table have it: (parts, relatives agreeing),
    or None unless nearly all of them agree on every boundary and the result is a complete CDS of
    about their length. `region`: (start, end), end may pass the end of the sequence; without it
    the whole genome is searched."""
    t, n = table or R.panel(), len(seq)
    exons, k = Counter(t.exons[rows].tolist()).most_common(1)[0]
    if k < LEAST or k < SHARE * len(rows):
        return None
    rows = rows[t.exons[rows] == exons]
    a, b = region or (0, n + R.WIDTH)
    there = R.circular(seq, a, b)
    text = {1: R.as_array(there), -1: R.as_array(there.translate(R._COMP)[::-1])}
    placed = []
    for j in range(2 * exons):
        votes = Counter()
        for w in t.windows[t.wid[t.at[rows] + j]]:
            (score, at), d = max(((R.scan(text[d], w), d) for d in (1, -1)), key=lambda h: h[0][0])
            if score >= SURE * R.WIDTH:
                x = at + (R.OUT if j % 2 == 0 else R.IN)
                votes[(a + x if d == 1 else b - x) % n, d] += 1
        if not votes:
            return None
        where, k = votes.most_common(1)[0]
        if k < LEAST or k < (SHARE_EDITED if edited else SHARE) * sum(votes.values()):
            return None
        placed.append((*where, k))
    if len({d for _, d, _ in placed}) > 1:
        return None
    parts = []
    for (s, d, _), (e, _, _) in zip(placed[::2], placed[1::2]):
        s, e = (s, e) if d == 1 else (e, s)
        parts.append((s, e if e > s else e + n, d))
    length, usual = sum(e - s for s, e, _ in parts), float(np.median(t.length[rows]))
    if not alike(length, usual) or sound(parts, seq, edited):
        return None
    along = [(x[0] - parts[0][0]) * x[2] % n for x in parts]         # exons in their order, not far apart
    if along != sorted(along) or along[-1] > 6000:
        return None
    return parts, min(k for *_, k in placed)


def asked(name, ranked, table=None, skip=()):
    """The rows of the table for a CDS in the nearest plastomes that have it."""
    t = table or R.panel()
    of = {int(t.genome[r]): int(r) for r in t.rows("CDS", name)[::-1]}
    near = [g for g, _ in ranked if g not in skip][:R.NEAREST]
    return np.array([of[g] for g in near if g in of], dtype=np.int64), len(near)


def rebuild(gene, seq, told, ranked, edited=False, table=None, skip=()):
    """A CDS built again from the ends the relatives have: (parts, relatives agreeing) or None.
    Done when its number of exons is not theirs, or when an end of an intron lies too far from
    theirs to be compared."""
    kind, name, parts = gene
    t = table or R.panel()
    if kind != "CDS" or not told or len({d for *_, d in parts}) > 1:
        return None
    other = told["exons"][len(parts)] <= (1 - SHARE) * sum(told["exons"].values())
    lost = len(parts) > 1 and any(sum(k for o, k in c.items() if o is not None) < LEAST <= c[None] for c in told["ends"][1:-1])
    if not other and not lost:
        return None
    rows, _ = asked(name, ranked, t, skip)
    if len(rows) < LEAST:
        return None
    n = len(seq)
    a, b = min(s for s, _, _ in parts), max(e for _, e, _ in parts)
    if b - a > n // 2:
        return None
    got = place(rows, name, seq, edited, (a - AROUND, b + AROUND) if b - a + 2 * AROUND < n else None, t)
    if got is None or not any(s % n < (e2 - 1) % n + 1 and s2 % n < (e - 1) % n + 1
                              for s, e, _ in got[0] for s2, e2, _ in parts):
        return None
    return got


def missing(genes, seq, ranked, edited=False, table=None, skip=()):
    """CDS that most of the nearest plastomes have and this annotation lacks: [(type, name of the
    table, parts, relatives agreeing, relatives that have it)], away from every CDS already there."""
    t = table or R.panel()
    have = {t.row_name(k, x) for k, x, _ in genes if k == "CDS"}
    taken = [(s, e) for k, _, parts in genes if k == "CDS" for s, e, _ in parts]
    out = []
    for name in t.genes:
        if not name.startswith("CDS|") or name in have or name[4:] in NOT_SOUGHT or name[4:7] == "orf":
            continue
        rows, near = asked(name[4:], ranked, t, skip)
        if len(rows) < max(LEAST, HAVE_IT * near):
            continue
        got = place(rows, name[4:], seq, edited, None, t)
        if got and not any(s < e2 and s2 < e for s, e, _ in got[0] for s2, e2 in taken):
            out.append(("CDS", name[4:], got[0], got[1], len(rows)))
            taken += [(s, e) for s, e, _ in got[0]]
    return out


def parts_of(feat, n):
    return R.whole(_coords.transcript_parts(feat, n), n)


def write_parts(feat, parts, n):
    """Give the feature these exons (in the order of transcription; an end may pass n)."""
    exons, strands = [], []
    for s, e, d in parts:
        s, e = s % n, (e - 1) % n + 1
        pieces = [(s, e)] if s < e else [(s, n), (0, e)][::d]
        exons += pieces
        strands += [d] * len(pieces)
    if feat.exon_strands:                                    # trans-spliced: the order is kept
        feat.exons, feat.exon_strands = exons, strands
        if feat.start < feat.end:
            feat.start, feat.end = min(s for s, _ in exons), max(e for _, e in exons)
        return
    first, final = (parts[0], parts[-1]) if feat.strand != -1 else (parts[-1], parts[0])
    feat.start, feat.end = first[0] % n, (final[1] - 1) % n + 1
    feat.exons = sorted(exons) if len(exons) > 1 or feat.exons else []


def _words(name, moves, parts):
    last = 2 * len(parts) - 1
    text = []
    for j, o, k, of in moves:
        what = "start" if j == 0 else "end" if j == last else \
            ("end of exon %d" if j % 2 else "start of exon %d") % (j // 2 + 1)
        text.append("%s moved %d bp %sstream, where %d of %d related plastomes have it"
                    % (what, abs(o), "down" if o > 0 else "up", k, of))
    return "; ".join(text)


def run(annotations, genome_seq, gene_catalog=None):
    """settle, rebuild and missing on a finished annotation. Returns (annotations, {id of a
    feature: what the relatives say about its final ends}, [line for the log], ranked relatives)."""
    from ..core.feature import Feature
    from ..core.finalize import COMPLETED_3P, MOVED_5P
    seq, n = genome_seq.upper(), len(genome_seq)
    of = [a for a in annotations if a.gene_type in ("CDS", "tRNA", "rRNA") and not a.is_pseudogene]
    genes = [(a.gene_type, a.gene_name, parts_of(a, n)) for a in of]
    ranked = R.nearest(genes, seq)
    edited, leave = R.edits_stops(ranked), too_few(ranked)
    log, told_of = [], {}
    ask = lambda gene: R.support(gene, seq, ranked, reach=REACH_EDITED if edited and gene[0] == "CDS" else R.REACH)
    for i, (a, gene) in enumerate(zip(of, genes)):
        told = told_of[id(a)] = ask(gene)
        if gene[0] == "tRNA" or leave:
            continue
        built = rebuild(gene, seq, told, ranked, edited)
        if built:
            new, text = built[0], "placed again from the gene ends of %d related plastomes: %d exon(s) instead of %d" \
                % (built[1], len(built[0]), len(gene[2]))
        else:
            new, moves = settle(gene, seq, told, edited)
            text = _words(a.gene_name, moves, gene[2])
        if not text:
            continue
        ends = R.boundaries(gene[2])[0][0] != R.boundaries(new)[0][0], R.boundaries(gene[2])[-1][0] != R.boundaries(new)[-1][0]
        a.notes = [x for x in a.notes if not str(x).startswith(tuple(         # no longer true
            t for t, gone in zip((MOVED_5P, COMPLETED_3P), ends) if gone) or ("\0",))]
        write_parts(a, new, n)
        a.notes.append(NOTE + text)
        genes[i] = (gene[0], gene[1], new)
        told_of[id(a)] = ask(genes[i])
        log.append("%s: %s" % (a.gene_name, text))
    usual = re.compile(r"[a-z]{3,4}([A-Z]\d*|\d+)")           # rpoC2, not rpoc2 or RpoC2
    names = {x.lower(): x for x in sorted(gene_catalog or {}, key=lambda x: bool(usual.fullmatch(x)))}
    ours = {v: k.split("|")[1] for k, v in R.panel().alias.items() if k.startswith("CDS|")}
    for kind, name, parts, k, have in (() if leave else missing(genes, seq, ranked, edited)):
        a = Feature(gene_name=ours.get("CDS|" + name, names.get(name, name)), gene_type=kind,
                    start=0, end=1, strand=parts[0][2], engine="R", confidence=0.5, flag="MEDIUM")
        write_parts(a, parts, n)
        a.has_intron = len(parts) > 1
        text = "found by the gene ends of %d related plastomes, %d of which have it here" % (have, k)
        a.notes.append(NOTE + text)
        annotations = annotations + [a]
        of.append(a)
        genes.append((kind, a.gene_name, parts))
        told_of[id(a)] = ask(genes[-1])
        log.append("%s: %s" % (a.gene_name, text))
    for a, (kind, name, parts) in zip(of, genes):
        told = told_of[id(a)]
        if kind != "CDS" or not told or 2 * told["exons"][len(parts)] <= sum(told["exons"].values()):
            continue
        a.acg_agreed = spliced(parts, seq)[:3] == "ACG" and agreed(told["ends"][0]) == 0
        ends = [agreed(told["ends"][j], SHARE_EDITED) for j in (0, -1)]
        a.edits_stops = edited and 0 in ends and not any(ends) and not sound(parts, seq, True)
    return annotations, told_of, log, ranked
