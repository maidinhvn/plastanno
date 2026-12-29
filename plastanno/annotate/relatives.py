"""Where do related plastomes begin and end this gene?

The package holds a table of the gene ends in published plastomes: for every CDS, tRNA and rRNA
gene the 36 bases around each of its boundaries (first base, last base, and both ends of every
intron). A finished annotation is compared with it in two steps:

  1. `nearest` ranks the plastomes of the table by the bases around all gene ends of this
     genome, so relatedness is judged over the whole plastome and needs no taxonomy;
  2. `support` lays the windows of the nearest ones over each boundary of each gene and counts
     where they put it: here, some bases away, or nowhere near.

Nothing here decides a coordinate. The counts say how usual a gene end is among the relatives,
not whether it is right: published annotations repeat each other's mistakes.
"""
from collections import Counter
from pathlib import Path

import numpy as np

IN, OUT = 18, 18                 # bases of a window inside and outside the exon
WIDTH = IN + OUT
REACH = 90                       # how far from the boundary a relative's end is looked for
NEAREST = 20                     # relatives asked per gene
PER_GENUS = 2                    # of one genus, so that a large genus has no majority
LEAST_IDENTITY = 22 / 36         # of a window, for an end to count as found (chance: about 1 in 200)
TABLE = Path(__file__).resolve().parent.parent / "data" / "gene_ends.npz"

_COMP = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")
_panel = None


def circular(seq, a, b):
    """seq[a:b] on the circle; a may be negative and b may pass the end."""
    n = len(seq)
    if 0 <= a and b <= n:
        return seq[a:b]
    return "".join(seq[i % n] for i in range(a, b))


def whole(parts, n):
    """[(start, end, strand)] with an exon written in two pieces at position 1 joined again; its
    end then passes n."""
    parts, i = list(parts), 0
    while i + 1 < len(parts):
        (s, e, d), (s2, e2, d2) = parts[i], parts[i + 1]
        if d == d2 == 1 and e == n and s2 == 0:
            parts[i:i + 2] = [(s, n + e2, 1)]
        elif d == d2 == -1 and s == 0 and e2 == n:
            parts[i:i + 2] = [(s2, n + e, -1)]
        else:
            i += 1
    return parts


def boundaries(parts):
    """[(position, strand, kind)] in the order of transcription; kind 1 begins an exon, -1 ends it.

    `parts` are the exons as (start, end, strand), 0-based half-open, in that order. A position
    lies between two bases, so the two ends of a gene are its start and its end.
    """
    out = []
    for s, e, d in parts:
        out += [(s, d, 1), (e, d, -1)] if d == 1 else [(e, d, 1), (s, d, -1)]
    return out


def window(seq, pos, strand, kind, pad=0):
    """The bases around a boundary in the direction of transcription, `pad` more on each side."""
    before, after = (OUT, IN) if kind == 1 else (IN, OUT)
    if strand == 1:
        return circular(seq, pos - before - pad, pos + after + pad)
    return circular(seq, pos - after - pad, pos + before + pad).translate(_COMP)[::-1]


def as_array(text):
    return np.frombuffer(text.encode("ascii", "replace"), dtype=np.uint8)


class Panel:
    """The table. genomes: accession, species, genus, family, order, CDS with inner stop codons.
    rows of a gene: genome, number of exons, length, place of its first window number in `wid`."""

    def __init__(self, path=TABLE):
        with np.load(path, allow_pickle=False) as z:
            self.genomes = [tuple(x.split("\t")) for x in z["genomes"].tolist()]
            self.genes = {g: i for i, g in enumerate(z["genes"].tolist())}
            self.alias = dict(x.split("\t") for x in z["alias"].tolist())
            self.first = z["first"]                              # gene -> its rows
            self.genome, self.exons = z["genome"].astype(np.int64), z["exons"].astype(np.int64)
            self.length = z["length"].astype(np.int64)
            self.wid = np.cumsum(z["wid"].astype(np.int64))      # stored as differences
            self.windows = np.frombuffer(b"ACGT", dtype=np.uint8)[
                np.stack([(z["packed"] >> s) & 3 for s in (6, 4, 2, 0)], axis=2)
                .reshape(len(z["packed"]), -1)[:, :WIDTH]]
        self.at = np.concatenate([[0], np.cumsum(2 * self.exons)])

    def row_name(self, kind, name):
        """The name of a gene in the table."""
        return self.alias.get(kind + "|" + name, kind + "|" + name.lower())

    def rows(self, kind, name):
        g = self.genes.get(self.row_name(kind, name))
        return np.arange(0) if g is None else np.arange(self.first[g], self.first[g + 1])


def panel():
    global _panel
    if _panel is None:
        _panel = Panel()
    return _panel


def scan(text, w):
    """(best number of equal bases, its position) of the window w along `text`; -1 when tied."""
    n = len(text) - len(w) + 1
    same = np.zeros(n, dtype=np.uint8)
    for i, c in enumerate(w):
        same += text[i:i + n] == c
    best = int(same.max())
    at = np.flatnonzero(same == best)
    return (best, int(at[0])) if len(at) == 1 else (0, -1)


def group_ii(seq, pos, strand):
    """Does an intron that begins at this boundary begin as group II introns do, with GTGYG?"""
    w = window(seq, pos, strand, -1)[IN:IN + 5]
    return w[:3] + w[4:] == "GTGG" and w[3] in "CT"


def nearest(genes, seq, table=None):
    """Genomes of the table, most similar first: [(number, identity)].

    genes: [(type, name, parts)]. Identity is over the windows of all boundaries that genome
    and table entry share; an entry that lacks more than half of the genes is left out.
    """
    t = table or panel()
    same, seen = np.zeros(len(t.genomes)), np.zeros(len(t.genomes))
    asked = 0
    for kind, name, parts in genes:
        rows = t.rows(kind, name)
        rows = rows[t.exons[rows] == len(parts)]
        if not len(rows):
            continue
        B = boundaries(parts)
        asked += len(B)
        for j, b in enumerate(B):
            ids = t.wid[t.at[rows] + j]
            uniq, back = np.unique(ids, return_inverse=True)
            hit = (t.windows[uniq] == as_array(window(seq, *b))).mean(1)[back]
            np.add.at(same, t.genome[rows], hit)
            np.add.at(seen, t.genome[rows], 1)
    good = np.flatnonzero(seen >= max(1, asked / 2))
    score = same[good] / seen[good]
    return [(int(good[i]), float(score[i])) for i in np.lexsort((good, -score))]


def edits_stops(ranked, table=None, count=NEAREST, skip=()):
    """Do the nearest plastomes read through stop codons? True in ferns and hornworts, whose RNA
    editing turns U into C as well: most of their published plastomes have many such CDS."""
    t = table or panel()
    near = [int(t.genomes[g][5]) for g, _ in ranked if g not in skip][:count]
    return bool(near) and sum(x >= 3 for x in near) * 2 > len(near)


def support(gene, seq, ranked, table=None, count=NEAREST, skip=(), reach=REACH):
    """What the nearest relatives that have this gene say about it.

    `reach` is how far the first and the last boundary are looked for; the ends of introns are
    looked for within REACH.

    Returns None when fewer than one has it, or a dict:
      relatives  how many were asked;  exons  Counter of their numbers of exons
      ends       per boundary, Counter {offset in bases, downstream positive: votes};
                 the key None counts relatives whose end was not found
      group II   for every intron of ours, whether it begins with GTGYG;  begins  our first three bases
      length     the median length of their coding sequence or RNA
    """
    t = table or panel()
    kind, name, parts = gene
    rows = t.rows(kind, name)
    if not len(rows):
        return None
    of = {}
    for r in rows:
        of.setdefault(int(t.genome[r]), int(r))
    chosen, per = [], Counter()
    for g, _ in ranked:
        if g not in of or g in skip or per[t.genomes[g][2]] >= PER_GENUS:
            continue
        per[t.genomes[g][2]] += 1
        chosen.append(of[g])
        if len(chosen) == count:
            break
    if not chosen:
        return None
    chosen = np.array(chosen)
    exons = Counter(t.exons[chosen].tolist())
    alike = chosen[t.exons[chosen] == len(parts)]
    ends = []
    for j, (pos, strand, turn) in enumerate(boundaries(parts)):
        votes = Counter()
        far = reach if j in (0, 2 * len(parts) - 1) else REACH
        if len(alike):
            text = as_array(window(seq, pos, strand, turn, far))
            here = np.lib.stride_tricks.sliding_window_view(text, WIDTH)
            hits = (here[None] == t.windows[t.wid[t.at[alike] + j]][:, None]).sum(2)
            for row in hits:
                best = row.max()
                where = np.flatnonzero(row == best)
                if best < round(LEAST_IDENTITY * WIDTH) or len(where) > 1:
                    votes[None] += 1
                else:
                    votes[int(where[0]) - far] += 1
        ends.append(votes)
    return {"relatives": len(chosen), "exons": exons, "ends": ends,
            "group II": [group_ii(seq, pos, d) for pos, d, turn in boundaries(parts)[:-1] if turn == -1],
            "begins": window(seq, *boundaries(parts)[0])[OUT:OUT + 3],
            "length": float(np.median(t.length[alike if len(alike) else chosen])),
            "names": [t.genomes[int(t.genome[r])] for r in chosen]}
