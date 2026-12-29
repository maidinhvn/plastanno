"""Where the parts of rps12 lie, for a genome in which the usual way builds no rps12.

The usual way (special_cases.handle_rps12) needs a call of one of the engines that begins with the start codon of
exon 1. Without one it took a piece of exon 2 for exon 1, failed, and the gene was lost: 57 of 1,705 genomes, among
them all green algae of which rps12 is one uninterrupted gene.

Two blocks of the reference proteins are compared with the six frames of the genome, without gaps: residues 2-38 (all
of exon 1 but the start codon) and residues 39-115 (exon 2). Both are so well conserved that no threshold has to be
tuned finely. On 1,647 genomes with a known rps12 the match of exon 1 ends where exon 1 ends in 1,644; true matches have
27 or more of the 37 residues, chance matches up to 16.
"""
import re

import numpy as np
from Bio.Data import CodonTable

EXON1 = slice(1, 38)
EXON2 = slice(38, 115)
LEAST = {37: 22, 77: 54}         # residues that must agree with one reference: 60% and 70%
_UPSTREAM = 8                    # codons before residue 2 in which the start codon is sought

_AA = "*ACDEFGHIKLMNPQRSTVWYX"
_BASE = np.full(256, 4, np.uint8)
for _i, _c in enumerate("ACGT"):
    _BASE[ord(_c)] = _BASE[ord(_c.lower())] = _i
_CODON = np.full(125, _AA.index("X"), np.uint8)
_TABLE = CodonTable.unambiguous_dna_by_id[11]
for _i, _a in enumerate("ACGT"):
    for _j, _b in enumerate("ACGT"):
        for _k, _c in enumerate("ACGT"):
            _CODON[25 * _i + 5 * _j + _k] = _AA.index(_TABLE.forward_table.get(_a + _b + _c, "*"))


def _rc(seq):
    return seq[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))


def _blocks(refs, part):
    """The different forms of one part. A reference that does not begin with Met is left out: in two of them
    exon 1 was read from the wrong strand when the database was made."""
    width = part.stop - part.start
    return sorted({r[part] for r in refs if r[:1] == "M" and len(r) >= part.stop
                   and re.fullmatch("[%s]{%d}" % (_AA[1:], width), r[part])})


def _matches(strands, blocks):
    """[(score, strand, position on that strand)] of the best places, none overlapping another; the copies of a
    repeat are all kept, anything clearly worse than the best is not."""
    if not blocks:
        return []
    width = len(blocks[0])
    least = LEAST[width]
    ref = np.array([[_AA.index(c) for c in b] for b in blocks], np.uint8)
    seen = np.zeros((width, len(_AA)), bool)
    for k in range(width):
        seen[k, ref[:, k]] = True
    n = len(strands[1])
    hits = []
    for strand, seq in strands.items():
        b = _BASE[np.frombuffer((seq + seq[:3 * width + 2]).encode("latin-1"), np.uint8)].astype(np.int32)
        aa = _CODON[25 * b[:-2] + 5 * b[1:-1] + b[2:]]
        bound = np.zeros(n, np.uint8)        # residues known from any reference at this place
        for k in range(width):
            bound += seen[k][aa[3 * k:3 * k + n]]
        for i in np.nonzero(bound >= least)[0]:
            window = aa[i:i + 3 * width:3]
            score = int((ref == window).sum(axis=1).max())
            if score >= least and 0 not in window:                      # 0 is the stop codon
                hits.append((score, strand, int(i)))
    hits.sort(key=lambda h: (-h[0], -h[1], h[2]))
    kept = []
    for h in hits:
        lo = _forward(h[1], h[2], h[2] + 3 * width, n)[0]
        apart = all(min((lo - x) % n, (x - lo) % n) >= 3 * width for x in (
            _forward(k[1], k[2], k[2] + 3 * width, n)[0] for k in kept))
        if h[0] >= 0.9 * hits[0][0] and apart:
            kept.append(h)
    return kept


def _forward(strand, i, j, n):
    """[i, j) read along `strand`, as (start, end) on the plus strand; start > end where it crosses the origin."""
    if strand == -1:
        i, j = n - j, n - i
    i %= n
    j = i + 0 if j == i else (j - 1) % n + 1
    return i, j


def find(genome, refs, starts):
    """Return (whole, exon1, exon2): lists of (start, end, strand).

    whole: genes in one piece, from the start codon to the stop codon; exon1: from the start codon to the end of
    residue 38; exon2: residues 39 to 115, whose beginning is the beginning of exon 2.
    """
    n = len(genome)
    if n < 600:
        return [], [], []
    genome = genome.upper()
    strands = {1: genome, -1: _rc(genome)}
    first = []
    for _score, st, i in _matches(strands, _blocks(refs, EXON1)):
        seq = strands[st]
        for back in range(1, _UPSTREAM + 1):
            p = i - 3 * back
            codon = "".join(seq[(p + x) % n] for x in range(3))
            if codon == "ATG" or (back == 1 and codon in starts):
                first.append((st, p, i + 3 * (EXON1.stop - EXON1.start)))
                break
            if codon in _TABLE.stop_codons:
                break
    second = [(st, i, i + 3 * (EXON2.stop - EXON2.start))
              for _score, st, i in _matches(strands, _blocks(refs, EXON2))]
    whole = []
    for st, p, _q in first:
        seq = strands[st]
        for stop in range(p, p + 750, 3):
            if "".join(seq[(stop + x) % n] for x in range(3)) in _TABLE.stop_codons:
                break
        else:
            continue
        if any(s == st and p < i2 + k < j2 + k <= stop and (i2 + k - p) % 3 == 0
               for s, i2, j2 in second for k in (0, n)):
            whole.append(_forward(st, p, stop + 3, n) + (st,))
    place = lambda found: [_forward(st, p, q, n) + (st,) for st, p, q in found]
    return whole, place(first), place(second)
