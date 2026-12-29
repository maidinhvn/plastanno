#!/usr/bin/env python3
"""
plastome_circular_map.py  —  Circular plastome (chloroplast genome) map.

Draws a circular map from a single GenBank file:
  * genes as block arrows on both sides of a ring: plus strand OUTSIDE, minus strand
    INSIDE; the exons of one gene are joined by a thin line, the last one has the arrow head
  * genes coloured by functional class
  * the ring shows the quadripartite structure (LSC / IRb / SSC / IRa) at the real
    inverted-repeat boundaries, with the region names written on it
  * the name of EVERY gene, spread so that no two names touch, with leader lines

Print size: gene names are 7 pt on a page about 170 mm wide (a full journal page
width). A genome with more genes than fit gets a larger circle and page, not
smaller names. All positions below are in mm, with the centre of the circle at 0.

Inverted-repeat detection (for the ring), in order of preference:
  1. --ir  jlb,jsb,jsa,jla            (you supply the four junction coords, 1-based)
  2. self-BLAST  (needs `blastn` on PATH)  -> longest minus-strand self-hit = IR
  3. annotated `repeat_region` features in the GenBank file
  4. none found -> a plain ring, without regions

Dependencies: biopython, numpy, matplotlib   (+ NCBI blastn for option 2)

Usage:
  python plastome_circular_map.py genome.gb
  python plastome_circular_map.py genome.gb --out mymap --rotate 180
  python plastome_circular_map.py genome.gb --ir 84244,111291,128863,155910

License: free to use/modify (CC0 / public domain).
"""
import argparse, math, os, re, subprocess, sys, tempfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.patches import Polygon, Rectangle
from matplotlib.textpath import TextPath
from Bio import SeqIO

PT = 25.4 / 72                         # mm per point


def _slug(s):
    """Filesystem-safe token from a free-text name (organism)."""
    return re.sub(r"[^A-Za-z0-9]+", "_", (s or "")).strip("_")


# ----------------------------------------------------------------------------
# Gene functional classification -> (label, colour).  Edit freely.
# The colours (Okabe-Ito, two of them adjusted) stay apart from each other and
# from the greys of the ring, also for colour-blind readers.
# ----------------------------------------------------------------------------
CLASSES = [
    ("Photosynthesis",              "#009E73"),
    ("NADH dehydrogenase",          "#F0E442"),
    ("Ribosomal proteins",          "#D55E00"),
    ("RNA polymerase",              "#CC79A7"),
    ("tRNA",                        "#1A1A1A"),
    ("rRNA",                        "#0072B2"),
    ("Other (ycf, matK, …)",        "#8FD3F4"),
]
RING = {"LSC": "#EDEDED", "SSC": "#EDEDED", "IRa": "#B8B8B8", "IRb": "#B8B8B8", None: "#EDEDED"}


def categorize(gene_name):
    n = gene_name.lower()
    if n.startswith(("psa", "psb", "pet", "atp")) or n == "rbcl":
        return CLASSES[0]
    for prefixes, i in (("ndh", 1), (("rpl", "rps"), 2), ("rpo", 3), ("trn", 4), ("rrn", 5)):
        if n.startswith(prefixes):
            return CLASSES[i]
    return CLASSES[6]


# ----------------------------------------------------------------------------
# Inverted-repeat detection
# ----------------------------------------------------------------------------
def ir_from_blast(seq):
    """Self-BLAST; return (jlb, jsb, jsa, jla, lsc, ir, ssc) 1-based, or None.

    jlb..jsb is IRb and jsa..jla is IRa, going clockwise: LSC, IRb, SSC, IRa.
    """
    L = len(seq)
    try:
        with tempfile.TemporaryDirectory() as td:
            fa = os.path.join(td, "s.fa")
            with open(fa, "w") as fh:
                fh.write(f">q\n{seq}\n")
            out = subprocess.run(
                ["blastn", "-query", fa, "-subject", fa, "-evalue", "1e-30",
                 "-word_size", "20", "-dust", "no", "-perc_identity", "90",
                 "-outfmt", "6 length qstart qend sstart send sstrand"],
                capture_output=True, text=True, timeout=600).stdout
    except Exception:
        return None
    best = None
    for ln in out.strip().splitlines():
        f = ln.split("\t")
        if len(f) < 6 or f[5] != "minus":
            continue
        length = int(f[0])
        if best is None or length > best[0]:
            best = (length, (int(f[1]), int(f[2])), (int(f[3]), int(f[4])))
    if not best or best[0] < 4000:
        return None
    _, q, s = best
    first, second = sorted([(min(q), max(q)), (min(s), max(s))])
    between = second[0] - first[1] - 1
    outside = L - second[1] + first[0] - 1
    # The shorter single-copy stretch is the SSC; IRb is the copy before it.
    irb, ira = (first, second) if between <= outside else (second, first)
    return (*irb, *ira, max(between, outside), best[0], min(between, outside))


def ir_from_regions(found, L):
    """The same seven numbers from the regions the run has found ({name: (start, end)}, 0-based,
    half-open, start > end across position 1), so that the map and the .report agree; or None."""
    if not all(k in (found or {}) for k in ("LSC", "IRb", "SSC", "IRa")):
        return None
    size = {k: (e - s) % L or L for k, (s, e) in found.items()}
    (bs, be), (as_, ae) = found["IRb"], found["IRa"]
    return (bs % L + 1, (be - 1) % L + 1, as_ % L + 1, (ae - 1) % L + 1, size["LSC"], size["IRb"], size["SSC"])


def ir_from_annotation(rec):
    """Use annotated repeat_region features (>=2) as IR, or None."""
    irs = [(int(f.location.start) + 1, int(f.location.end))
           for f in rec.features if f.type == "repeat_region"]
    irs = [x for x in irs if x[1] - x[0] > 4000]
    if len(irs) < 2:
        return None
    irs.sort(); first, second = irs[0], irs[1]; L = len(rec.seq)
    between = second[0] - first[1] - 1
    outside = L - second[1] + first[0] - 1
    irb, ira = (first, second) if between <= outside else (second, first)
    return (*irb, *ira, max(between, outside), second[1] - second[0] + 1, min(between, outside))


def regions(ir, L):
    """[(name, start, length)], 0-based, clockwise, from the four junctions; [] without an IR."""
    if not ir:
        return []
    jlb, jsb, jsa, jla = ir[:4]
    return [("LSC", jla % L, (jlb - 1 - jla) % L), ("IRb", jlb - 1, (jsb - jlb + 1) % L),
            ("SSC", jsb % L, (jsa - 1 - jsb) % L), ("IRa", jsa - 1, (jla - jsa + 1) % L)]


# ----------------------------------------------------------------------------
# Fonts and names
# ----------------------------------------------------------------------------
NAME_PT, RING_PT, TEXT_PT = 7.0, 7.5, 7.5     # gene names, region names, centre and legend


def _font():
    """The first of these families that is installed; DejaVu Sans comes with matplotlib."""
    for family in ("Arial", "Liberation Sans"):
        try:
            findfont(FontProperties(family=family, style="italic"), fallback_to_default=False)
            return family
        except ValueError:
            continue
    return "DejaVu Sans"


def _rc(family):
    """Settings for the map only: the caller's own matplotlib settings stay as they are.
    Fonts are embedded as TrueType in the PDF (journals reject Type 3); SVG keeps text as text."""
    return {"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
            "font.family": "sans-serif", "font.sans-serif": [family, "DejaVu Sans"],
            "mathtext.fontset": "custom", "mathtext.rm": family, "mathtext.it": family + ":italic",
            "mathtext.bf": family + ":bold", "mathtext.sf": family, "mathtext.tt": family, "mathtext.cal": family}


def _mathit(name: str) -> str:
    """Italicise a name with mathtext, escaping what mathtext would swallow.

    The name goes inside $\\mathit{...}$, so every character mathtext treats as
    markup has to be escaped first. Without this an accession used in place of a
    binomial -- which is what happens when --organism is not given -- rendered
    wrongly: NC_053537.1 came out as "NC" with a subscript zero followed by
    53537.1, because mathtext read the underscore as a subscript operator.

    Done one character at a time on purpose. Doing it as a sequence of
    str.replace calls means each pass can rewrite what an earlier pass emitted:
    the space in "\\backslash " was itself turned into "\\ " by the pass that
    handles spaces.
    """
    out = []
    for ch in name:
        if ch == "\\":
            out.append(r"\backslash ")   # mathtext has no escape for a literal one
        elif ch == " ":
            out.append(r"\ ")
        elif ch in "${}^_#&%~":
            out.append("\\" + ch)
        else:
            out.append(ch)
    return "$\\mathit{" + "".join(out) + "}$"


_RANK = re.compile(r"(?<!\S)(var\.|subsp\.|ssp\.|f\.|sp\.|cf\.|aff\.|\u00d7)(?!\S)")


def scientific(name):
    """A taxon name in italics, but its rank upright: Solanum lycopersicum var. cerasiforme."""
    return " ".join(x if _RANK.fullmatch(x) else _mathit(x.strip()) for x in _RANK.split(name) if x.strip())


def centre(name, organism, L):
    """The lines in the middle of the map: the species in italics and the length. The name of the
    sample is that of the file; it stands here, upright, only when no species was given."""
    return [name if organism in (name, "") else scientific(organism), f"{L:,} bp"]


class _Ink:
    """Outlines of words in mm, base line at 0: how much room a name really takes."""
    BIN = 0.1                                                  # mm

    def __init__(self, family, size, **style):
        self.font, self.size, self.cache = FontProperties(family=family, **style), size, {}

    def __call__(self, word):
        """Points along the outlines, about 0.05 mm apart."""
        if word not in self.cache:
            polys = TextPath((0, 0), word.replace("$", r"\$"), size=self.size, prop=self.font).to_polygons()
            pts = [np.zeros((1, 2))]
            for p in polys:
                p = np.asarray(p) * PT
                d = np.diff(p, axis=0)
                k = np.ceil(np.hypot(d[:, 0], d[:, 1]) / 0.05).astype(int)
                i = np.repeat(np.arange(len(k)), k)            # segment of each point
                t = (np.arange(len(i)) - np.repeat(np.cumsum(k) - k, k)) / np.repeat(k, k)
                pts.append(p[i] + d[i] * t[:, None])
            self.cache[word] = np.concatenate(pts[1:] or pts)
        return self.cache[word]

    def width(self, word):
        return float(self(word)[:, 0].max())

    def edges(self, word, inward, right):
        """How far a word on the circle reaches clockwise and counterclockwise of its base line.
        inward: a name of the inner side; right: in the right half, where names read outwards.
        Returns (first bin, clockwise, counterclockwise), in bins along the radius from where names start."""
        key = (word, inward, right)
        if key not in self.cache:
            p = self(word)
            x = p[:, 0] - (self.width(word) if right == inward else 0)     # that end sits at the radius
            i = np.floor((x if right else -x) / self.BIN).astype(int)
            low, high = np.full(np.ptp(i) + 1, np.inf), np.full(np.ptp(i) + 1, -np.inf)
            np.minimum.at(low, i - i.min(), p[:, 1])
            np.maximum.at(high, i - i.min(), p[:, 1])
            mid = X_HALF * self.size * PT
            self.cache[key] = (i.min(), mid - low, high - mid) if right else (i.min(), high - mid, mid - low)
        return self.cache[key]


# ----------------------------------------------------------------------------
# Layout
# ----------------------------------------------------------------------------
# Radii in mm for the usual plastome: names inside, minus strand, ring, plus strand, names outside
R_LAB_IN, R_REV, R_RING, R_FWD, R_LAB_OUT = 35.2, (39.6, 42.8), (43.05, 46.15), (46.4, 49.6), 52.8
X_HALF = 0.26           # half the height of a lower-case letter, as a share of the font size
CLEAR = 0.24            # mm of white between two neighbouring names
MIN_STEP = 2.0          # mm between two names where they start
MAX_SHIFT = 12.0        # mm a name may sit away from its gene before the circle grows
GROW, MAX_GROW = 1.03, 4.0


def loci(rec):
    """(name, strand, exons in transcription order) for everything that is drawn.

    One per gene feature. A trans-spliced gene (rps12) is split into its separate
    places, each on its own strand; a place shared by two features is kept once.
    """
    L, out = len(rec.seq), []
    for f in rec.features:
        if f.type != "gene":
            continue
        name = f.qualifiers.get("gene", f.qualifiers.get("locus_tag", ["?"]))[0]
        groups = []
        for p in f.location.parts:
            s, e = int(p.start), int(p.end)
            if e <= s or e - s > L * 0.4:
                continue
            strand = -1 if p.strand == -1 else 1
            if groups and groups[-1][0] == strand:
                # the next exon of one transcript lies a short way downstream (or overlaps a little)
                s0, e0 = groups[-1][1][-1]
                intron = (s - e0) % L if strand == 1 else (s0 - e) % L
                if intron < 10000 or intron > L - 100:
                    groups[-1][1].append((s, e))
                    continue
            groups.append((strand, [(s, e)]))
        for strand, exons in groups:
            if (name, strand, exons) not in out:
                out.append((name, strand, exons))
    return out


def _spread(a, gaps):
    """Positions at least gaps[i] after position i - 1, as close as possible (least squares) to a (sorted)."""
    d, blocks = np.cumsum(gaps), []
    for x, off in zip(a, d):
        blocks.append([x - off, 1])
        while len(blocks) > 1 and blocks[-2][0] > blocks[-1][0]:
            v, n = blocks.pop()
            w, m = blocks[-1]
            blocks[-1] = [(w * m + v * n) / (m + n), m + n]
    return np.repeat([v for v, _ in blocks], [n for _, n in blocks]) + d


def _pair_gap(ink, u, v, r, inward, right_u, right_v):
    """Smallest angle between name u and the next name v, clockwise, that leaves CLEAR between their ink.
    r: radius where the names start; inward: names of the inner side; right_*: in the right half of the circle.

    An angle m moves v away from u by m times the distance from the centre, so each place
    along the names gives the angle that it needs."""
    (iu, cw, _), (iv, _, ccw) = ink.edges(u, inward, right_u), ink.edges(v, inward, right_v)
    first, last = min(iu, iv) - 2, max(iu + len(cw), iv + len(ccw)) + 2
    a, b = np.full(last - first, -np.inf), np.full(last - first, -np.inf)
    a[iu - first:iu - first + len(cw)] = cw
    b[iv - first:iv - first + len(ccw)] = ccw
    b = np.max([np.roll(b, k) for k in (-2, -1, 0, 1, 2)], axis=0)         # ink a little further along counts too
    radius = r + (np.arange(first, last) + 0.5) * ink.BIN
    return max(MIN_STEP / r, float(np.max((CLEAR + a + b) / radius)))


def _line_gap(P, Q):
    """Smallest distance between two open polylines (0 if they cross)."""
    side = lambda a, b, c: (b[0]-a[0]) * (c[1]-a[1]) - (b[1]-a[1]) * (c[0]-a[0])

    def far(c, a, b):
        dx, dy = b[0] - a[0], b[1] - a[1]
        t = max(0.0, min(1.0, ((c[0]-a[0]) * dx + (c[1]-a[1]) * dy) / (dx*dx + dy*dy or 1.0)))
        return math.hypot(c[0] - a[0] - t*dx, c[1] - a[1] - t*dy)
    best = 1e9
    for a, b in zip(P[:2], P[1:]):                             # the last short piece ends at the name
        for c, d in zip(Q[:2], Q[1:]):
            if side(a, b, c) * side(a, b, d) < 0 and side(c, d, a) * side(c, d, b) < 0:
                return 0.0
            best = min(best, far(a, c, d), far(b, c, d), far(c, a, b), far(d, a, b))
    return best


def _names_of_side(items, L, rot, r_edge, r_lab, ink, last):
    """Place the names of one side. items: [(position in bp, name)]. Returns [(name, angle of the
    gene, angle of the name, bend of the leader line)], or None if they do not fit on this circle."""
    if not items:
        return []
    inward, n = r_lab < r_edge, len(items)
    items = sorted(items)
    turn = 2 * math.pi
    # cut the circle at the widest stretch without names, then spread along the line
    k = max(range(n), key=lambda i: (items[i][0] - items[i-1][0]) % L)
    items = items[k:] + items[:k]
    a0 = turn * items[0][0] / L + rot
    pos = np.array([turn * ((p - items[0][0]) % L) / L for p, _ in items])
    gaps = [0.0]
    for i in range(n):
        u, v = items[i][1], items[(i+1) % n][1]
        # near the top and the bottom a name may end up in either half: allow for all cases
        halves = [(True, False) if abs(x) < 0.36 else (x > 0,)
                  for x in (math.sin(a0 + pos[i]), math.sin(a0 + pos[(i+1) % n]))]
        gaps.append(max(_pair_gap(ink, u, v, r_lab, inward, p, q) for p in halves[0] for q in halves[1]))
    new = _spread(pos, gaps[:-1])
    if n > 1 and new[0] + turn - new[-1] < gaps[-1]:
        return None
    if not last and np.abs(new - pos).max() * r_lab > MAX_SHIFT:
        return None
    sgn = -1 if inward else 1
    A, B = a0 + pos, a0 + new
    at = lambda r, a: (r * math.sin(a), r * math.cos(a))
    line = lambda i, d: [at(r_edge + sgn*0.15, A[i]), at(r_edge + sgn*d, A[i]),
                         at(r_lab - sgn*0.9, B[i]), at(r_lab - sgn*0.3, B[i])]
    # bend each leader line where it stays farthest from its neighbours
    bend = [0.8] * n
    depths = [d for d in (0.5, 0.8, 1.1, 1.4, 1.7, 2.0, 2.3, 2.6) if d < abs(r_lab - r_edge) - 1.4]
    for _ in range(3):
        for i in range(n):
            near = [line(j, bend[j]) for j in range(max(0, i-2), min(n, i+3)) if j != i]
            if near and min(_line_gap(line(i, bend[i]), o) for o in near) < 0.35:
                bend[i] = max(depths, key=lambda d: min(0.40, min(_line_gap(line(i, d), o) for o in near))
                              - 0.01 * abs(d - 0.8))
    return [(items[i][1], A[i], B[i], line(i, bend[i])) for i in range(n)]


def layout(rec, ir, rotate_deg=180, family=None):
    """Where everything goes, in mm around the centre of the circle (y upwards)."""
    family = family or _font()
    L, rot, ink = len(rec.seq), math.radians(rotate_deg), _Ink(family, NAME_PT, style="italic")
    genes, grow = loci(rec), 1.0
    while True:
        add = (grow - 1) * R_RING[0]
        r_in, r_out = R_LAB_IN + add, R_LAB_OUT + add
        rev, ring, fwd = (tuple(r + add for r in b) for b in (R_REV, R_RING, R_FWD))
        sides = []
        for strand, r_edge, r_lab in ((1, fwd[1], r_out), (-1, rev[0], r_in)):
            items = []
            for name, s, exons in genes:
                if s == strand:                               # one name, at the largest exon
                    b, e = max(exons, key=lambda x: x[1] - x[0])
                    items.append(((b + e) / 2, name))
            sides.append(_names_of_side(items, L, rot, r_edge, r_lab, ink, grow * GROW > MAX_GROW))
            if sides[-1] is None:
                break
        else:
            break
        grow *= GROW
        if grow > MAX_GROW:
            raise ValueError("too many genes for a circular map")
    names = []
    for side, r_lab, outward in ((sides[0], r_out, True), (sides[1], r_in, False)):
        for name, _, b, line in side:
            right = math.sin(b) >= 0
            deg = (90 if right else 270) - math.degrees(b)
            c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
            u = 0.0 if right == outward else -ink.width(name)
            v = -X_HALF * NAME_PT * PT
            x, y = r_lab * math.sin(b) + u*c - v*s, r_lab * math.cos(b) + u*s + v*c
            names.append({"text": name, "x": x, "y": y, "rotation": deg % 360, "line": line,
                          "ink": ink(name) @ np.array([[c, s], [-s, c]]) + (x, y)})
    return {"rec": rec, "L": L, "rot": rot, "family": family, "genes": genes, "names": names,
            "regions": regions(ir, L), "rev": rev, "ring": ring, "fwd": fwd, "grow": grow}


# ----------------------------------------------------------------------------
# Drawing
# ----------------------------------------------------------------------------
def paint(ax, lay, organism):
    """Draw the circle on axes measured in mm, with its centre at (0, 0)."""
    L, rot = lay["L"], lay["rot"]
    ang = lambda p: 2 * math.pi * p / L + rot
    at = lambda r, a: (r * math.sin(a), r * math.cos(a))

    def band(r0, r1, p, q):
        """Outline of a stretch from p to q (bp); the first half runs along r1, the second back along r0."""
        t = [ang(x) for x in np.linspace(p, q, max(2, int(abs(q - p) / 60)))]
        return [at(r1, a) for a in t], [at(r0, a) for a in reversed(t)]

    def word(s, a, r, size):
        """A word along the ring, readable from outside in the lower half too."""
        up = math.cos(a) >= 0
        ink = _Ink(lay["family"], size, weight="bold")
        adv = [ink.width(ch) + 0.5 for ch in s]
        for i, ch in enumerate(s):
            b = a + (sum(adv[:i]) + adv[i]/2 - sum(adv)/2) / r * (1 if up else -1)
            ax.text(*at(r, b), ch, fontsize=size, fontweight="bold", ha="center", va="center_baseline",
                    rotation=-math.degrees(b) + (0 if up else 180), rotation_mode="anchor", zorder=5)

    # ring
    r0, r1 = lay["ring"]
    for name, start, n in lay["regions"] or [(None, 0, L)]:
        if n <= 0:
            continue
        out, back = band(r0, r1, start, start + n)
        ax.add_patch(Polygon(out + back, closed=True, fc=RING[name], ec="#6E6E6E", lw=0.4, zorder=2))
        if name and 2 * math.pi * n / L * r0 > 9:              # room for the name
            word(name, ang(start + n/2), (r0 + r1) / 2, RING_PT)

    # genes; long ones first, so that a gene inside an intron stays visible
    def length(g):
        return max(e for _, e in g[2]) - min(b for b, _ in g[2])
    for name, strand, exons in sorted(lay["genes"], key=length, reverse=True):
        r0, r1 = lay["fwd"] if strand == 1 else lay["rev"]
        mid, col = (r0 + r1) / 2, categorize(name)[1]
        for (b0, e0), (b1, e1) in zip(exons, exons[1:]):       # introns
            p, d = (e0, (b1 - e0) % L) if strand == 1 else (e1, (b0 - e1) % L)
            if d < L / 2:
                out, back = band(mid - 0.25, mid + 0.25, p, p + d)
                ax.add_patch(Polygon(out + back, closed=True, fc=col, ec="black", lw=0.25, zorder=3))
        for i, (b, e) in enumerate(exons):
            if i < len(exons) - 1:
                out, back = band(r0, r1, b, e)
                pts = out + back
            else:
                head = min((e - b) * 0.55, L * 0.0035)
                tip, p, q = (e, b, e - head) if strand == 1 else (b, e, b + head)
                out, back = band(r0, r1, p, q)
                pts = out + [at(mid, ang(tip))] + back
            ax.add_patch(Polygon(pts, closed=True, fc=col, ec="black", lw=0.3, joinstyle="round", zorder=4))

    # names
    for n in lay["names"]:
        ax.plot(*zip(*n["line"]), color="#7F7F7F", lw=0.3,
                solid_joinstyle="round", zorder=2.5)
        ax.text(n["x"], n["y"], n["text"].replace("$", r"\$"), fontsize=NAME_PT, style="italic",
                rotation=n["rotation"], rotation_mode="anchor", ha="left", va="baseline", zorder=6)

    lines = centre(lay["rec"].id, organism, L)
    for i, s in enumerate(lines):
        ax.text(0, 4.2 * ((len(lines) - 1) / 2 - i), s, fontsize=8, ha="center", va="center", zorder=6)


def legend_rows(lay):
    """[(colour or None, text, is a heading)]"""
    used = {categorize(name)[0] for name, _, _ in lay["genes"]}
    rows = [(None, "Gene class", True)]
    rows += [(col, lab, False) for lab, col in CLASSES if lab in used]
    size = {name: n for name, _, n in lay["regions"]}
    if size:
        rows += [(None, "Region", True)]
        rows += [(RING[k], f"{k}, {size[k]:,} bp", False) for k in ("LSC", "SSC")]
        if size["IRa"] == size["IRb"]:
            rows += [(RING["IRa"], f"IRa/IRb, {size['IRa']:,} bp each", False)]
        else:
            rows += [(RING[k], f"{k}, {size[k]:,} bp", False) for k in ("IRa", "IRb")]
    return rows + [(None, "Genes", True), (None, "Outside the ring: plus strand", False),
                   (None, "Inside the ring: minus strand", False)]


def paint_legend(ax, lay, x, y):
    """The legend, with its left edge at x and its middle at y (mm)."""
    rows = legend_rows(lay)
    y += (4.4 * (len(rows) - 1) + 3.0 * (sum(h for _, _, h in rows) - 1)) / 2
    for i, (col, text, heading) in enumerate(rows):
        if i:
            y -= 7.4 if heading else 4.4
        if col:
            ax.add_patch(Rectangle((x, y - 1.3), 4.2, 2.6, fc=col, ec="black", lw=0.3))
        for gene in ("ycf", "matK"):
            text = text.replace(gene, _mathit(gene)) if not heading else text
        ax.text(x + (5.6 if col else 0), y, text, fontsize=TEXT_PT, va="center",
                fontweight="bold" if heading else "normal")


def draw_map(rec, ir, organism, rotate_deg, out, dpi=600):
    """Write <out>.png, .pdf and .svg."""
    family = _font()
    with plt.rc_context(_rc(family)):
        lay = layout(rec, ir, rotate_deg, family)
        # page: the circle with its names, then the legend on the right
        pts = np.concatenate([n["ink"] for n in lay["names"]] +
                             [np.array([(-1, -1), (1, 1)]) * lay["fwd"][1]])
        (x0, y0), (x1, y1) = pts.min(0) - 1.0, pts.max(0) + 1.0
        ink = _Ink(family, TEXT_PT)
        rows = legend_rows(lay)
        leg_w = max(ink.width(t) + (5.6 if c else 0) for c, t, _ in rows)
        leg_h = 4.4 * len(rows) + 3.0 * 2 + 2
        if y1 - y0 < leg_h:
            y0, y1 = (y0 + y1 - leg_h) / 2, (y0 + y1 + leg_h) / 2
        w, h = x1 - x0 + 1.0 + leg_w + 1.0, y1 - y0
        fig = plt.figure(figsize=(w / 25.4, h / 25.4))
        try:
            ax = fig.add_axes([0, 0, 1, 1])
            ax.set_xlim(x0, x0 + w); ax.set_ylim(y0, y1); ax.axis("off")
            paint(ax, lay, organism)
            paint_legend(ax, lay, x1 + 1.0, 0.0)
            fig.savefig(f"{out}.png", dpi=dpi)                 # raster
            fig.savefig(f"{out}.pdf")                          # vector
            fig.savefig(f"{out}.svg")                          # vector
        finally:
            plt.close(fig)
    print(f"Saved {out}.{{png,pdf,svg}}  ({lay['L']:,} bp; {w:.0f} x {h:.0f} mm; PNG @ {dpi} dpi; "
          f"IR ring: {'yes' if ir else 'no'})")


def main():
    ap = argparse.ArgumentParser(description="Standalone circular plastome map from a GenBank file.")
    ap.add_argument("genbank", help="input GenBank (.gb) file with sequence + gene features")
    ap.add_argument("--out", help="output basename (default: <accession>_map)")
    ap.add_argument("--rotate", type=float, default=180,
                    help="rotate whole map by degrees (default 180 -> LSC on the left)")
    ap.add_argument("--ir", help="supply IR junctions instead of detecting: jlb,jsb,jsa,jla (1-based)")
    ap.add_argument("--organism", help="override organism name in title")
    ap.add_argument("--dpi", type=int, default=600,
                    help="raster (PNG) resolution; default 600 (line-art journal standard). "
                         "PDF/SVG are vector and resolution-independent.")
    a = ap.parse_args()

    rec = next(SeqIO.parse(a.genbank, "genbank"))
    seq = str(rec.seq).upper()
    gb_org = (rec.annotations.get("organism") or "").strip()
    organism = a.organism or (gb_org if _slug(gb_org) else rec.id)

    if a.ir:
        ir = tuple(int(x) for x in a.ir.split(","))
        if len(ir) != 4:
            ap.error("--ir needs four numbers: jlb,jsb,jsa,jla")
    else:
        ir = ir_from_blast(seq) or ir_from_annotation(rec)
        if ir is None:
            print("[warn] IR not detected (no blastn / no repeat_region) -> drawing a plain ring",
                  file=sys.stderr)

    # Descriptive output basename: <Organism>_<accession>_plastome_map (organism
    # from the GenBank ORGANISM header when present), e.g.
    # Nicotiana_tabacum_NC_001879.2_plastome_map — never a generic name.
    if a.out:
        out = a.out
    else:
        org_slug = _slug(gb_org)
        out = (f"{org_slug}_{rec.id}_plastome_map" if org_slug
               else f"{rec.id}_plastome_map")
    draw_map(rec, ir, organism, a.rotate, out, dpi=a.dpi)


if __name__ == "__main__":
    main()
