#!/usr/bin/env python3
"""The circular map: every gene drawn and named, names readable and apart, colours distinct.

Until 3.1.1 the names were 7 pt on a 15-inch page, about 4 pt once the map was
fitted to a journal page; "Other genes" and the inverted repeat had almost the
same orange; the plus-strand exons of a trans-spliced rps12 were drawn on the
minus side; the ring was wrong when position 1 lay in the SSC; and --ir reported
an LSC of 0 bp.
"""
import contextlib
import io
import itertools
import math
import os
import random
import re
import sys
import tempfile

import numpy as np
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from plastanno.viz import plastome_circular_map as M          # noqa: E402

RUN = [0]
FAIL = []


def check(label, got, want=True):
    RUN[0] += 1
    ok = got == want
    if not ok:
        FAIL.append("%s (got %r, want %r)" % (label, got, want))
    print("  %s %s" % ("ok  " if ok else "FAIL", label))


def gene(name, *parts):
    locs = [FeatureLocation(s, e, st) for s, e, st in parts]
    return SeqFeature(locs[0] if len(locs) == 1 else CompoundLocation(locs), type="gene",
                      qualifiers={"gene": [name]})


def record(length, genes, rid="TEST_1.1"):
    return SeqRecord(Seq("A" * length), id=rid, features=genes, annotations={"molecule_type": "DNA"})


def names_apart(lay):
    """Smallest distance (mm) between the ink of two names."""
    ink, best = [n["ink"][::2] for n in lay["names"]], 9.0
    for a, b in itertools.combinations(ink, 2):
        if np.all(a.min(0) - b.max(0) < 1) and np.all(b.min(0) - a.max(0) < 1):
            best = min(best, math.sqrt(((a[:, None] - b[None]) ** 2).sum(2).min()))
    return best


# ---- regions -----------------------------------------------------------------
random.seed(1)
rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))          # noqa: E731
lsc, irb, ssc = rnd(20000), rnd(6000), rnd(8000)
genome = lsc + irb + ssc + str(Seq(irb).reverse_complement())
L = len(genome)


def ring(seq):
    """{region: (start, length)} from the BLAST search, allowing a few chance bases at the junctions."""
    return {k: (s, n) for k, s, n in M.regions(M.ir_from_blast(seq), len(seq))}


for cut, where in ((0, "at the start of the LSC"), (29000, "inside the SSC"), (9000, "inside the LSC")):
    got = ring(genome[cut:] + genome[:cut])
    want = {"LSC": (0, 20000), "IRb": (20000, 6000), "SSC": (26000, 8000), "IRa": (34000, 6000)}
    off = max(max(min((s - w + cut) % L, (w - cut - s) % L), abs(n - m)) for k, (w, m) in want.items() for s, n in [got[k]])
    check("position 1 %s: the four regions are right" % where, off <= 6)
    check("  ... and add up to the genome", sum(n for _, n in got.values()), L)

whole = {"LSC": (0, 20000), "IRb": (20000, 26000), "SSC": (26000, 34000), "IRa": (34000, 40000)}
turned = {"LSC": (100, 20100), "IRb": (20100, 26100), "SSC": (26100, 34100), "IRa": (34100, 100)}       # IRa over position 1
sizes = lambda f: {k: (s, n) for k, s, n in M.regions(M.ir_from_regions(f, 40000), 40000)}               # noqa: E731
check("the regions of the run are drawn as they are",
      sizes(whole), {"LSC": (0, 20000), "IRb": (20000, 6000), "SSC": (26000, 8000), "IRa": (34000, 6000)})
check("  ... also with a repeat over position 1",
      sizes(turned), {"LSC": (100, 20000), "IRb": (20100, 6000), "SSC": (26100, 8000), "IRa": (34100, 6000)})
check("  ... with their sizes", M.ir_from_regions(turned, 40000)[4:], (20000, 6000, 8000))
check("one region is no repeat", M.ir_from_regions({"LSC": (0, 40000)}, 40000), None)

given = {k: n for k, _, n in M.regions((20001, 26000, 34001, 40000), 40000)}
check("--ir with four numbers gives every region its size", given, {"LSC": 20000, "IRb": 6000, "SSC": 8000, "IRa": 6000})
check("no inverted repeat, no regions", M.regions(None, 40000), [])

# ---- what is drawn -----------------------------------------------------------
rps12 = [gene("rps12", (72202, 72316, -1), (101044, 101276, -1), (100478, 100504, -1)),
         gene("rps12", (72202, 72316, -1), (143425, 143657, 1), (144197, 144223, 1))]
check("trans-spliced rps12: one place per locus, each on its own strand",
      sorted((s, len(x)) for _, s, x in M.loci(record(158000, rps12))), [(-1, 1), (-1, 2), (1, 2)])
near = record(30000, [gene("rps12", (8000, 8114, -1), (12600, 12832, -1), (12000, 12026, -1))])
check("  ... also when the first exon lies close to the others",
      sorted((s, len(x)) for _, s, x in M.loci(near)), [(-1, 1), (-1, 2)])
over = M.loci(record(100000, [gene("trnX", (99950, 100000, 1), (0, 30, 1))]))
check("a gene across position 1 stays one gene", [(s, len(x)) for _, s, x in over], [(1, 2)])

# a crowded genome: 60 neighbours on one strand, 20 far away, long and short names
genes = [gene("trn%s-UUU" % "ACDEFGHIKLMNPQRSTVWY"[i % 20], (1000 + 700 * i, 1080 + 700 * i, -1)) for i in range(60)]
genes += [gene("rps%d" % i, (60000 + 4500 * i, 61000 + 4500 * i, 1)) for i in range(20)]
genes += [gene("a_b$c$", (150500, 151000, 1))]
lay = M.layout(record(158000, genes), None)
check("every gene has its name", sorted(n["text"] for n in lay["names"]), sorted(g.qualifiers["gene"][0] for g in genes))
check("no two names touch", names_apart(lay) >= 0.10)
top = [gene(n, (39500 + 110 * i, 39560 + 110 * i, -1)) for i, n in enumerate(("rps8", "infA", "rpl36", "ndhb", "ycfl", "trnd"))]
for order in (top, top[::-1]):                               # names that read up and down side by side
    for turn in range(170, 191, 2):
        near = min([names_apart(M.layout(record(158000, [gene(g.qualifiers["gene"][0], (39500 + 110 * i, 39560 + 110 * i, st))
                                                         for i, g in enumerate(order)]), None, 90 + turn)) for st in (1, -1)])
        if near < 0.10:
            break
    check("no two names touch where the reading direction changes", near >= 0.10)
check("the circle grows when the names need more room", lay["grow"] > 1)
check("  ... and not when they do not", M.layout(record(158000, genes[60:]), None)["grow"], 1.0)
check("a genome without genes can be laid out", M.layout(record(158000, []), None)["names"], [])

# the check itself: with no room asked for, the names must collide
clear, step = M.CLEAR, M.MIN_STEP
M.CLEAR, M.MIN_STEP = -3.0, 0.5
check("(control) names do touch when the spacing is switched off", names_apart(M.layout(record(158000, genes), None)) < 0.10)
M.CLEAR, M.MIN_STEP = clear, step

# ---- files -------------------------------------------------------------------
before = dict(M.matplotlib.rcParams)
with tempfile.TemporaryDirectory() as td, contextlib.redirect_stdout(io.StringIO()):
    out = os.path.join(td, "x_map")
    M.draw_map(record(158000, genes + rps12), (92001, 118000, 132001, 158000), "Panax ginseng", 180, out, dpi=60)
    made = sorted(os.listdir(td))
    svg = open(out + ".svg", encoding="utf8").read()
check("the three files are written", made, ["x_map.pdf", "x_map.png", "x_map.svg"])
check("the caller's matplotlib settings are unchanged", dict(M.matplotlib.rcParams) == before)
sizes = [float(x) for x in re.findall(r"font-size: ([\d.]+)px", svg)] + [float(x) for x in re.findall(r"font: [^;\"]*?([\d.]+)px", svg)]
check("no text below 7 pt", min(sizes) >= 7.0)
check("a name with $ is drawn as it is", ">a_b$c$<" in svg)
check("the region sizes are in the legend", re.findall(r">(LSC|SSC|IR[^<]*), ([\d,]+ bp[^<]*)<", svg),
      [("LSC", "92,000 bp"), ("SSC", "14,000 bp"), ("IRa/IRb", "26,000 bp each")])

# ---- colours -----------------------------------------------------------------
# CIE Lab distance, in normal vision and in simulated colour blindness (Machado et al. 2009)
VISION = {"normal": np.eye(3),
          "protan": [[0.152286, 1.052583, -0.204868], [0.114503, 0.786281, 0.099216], [-0.003882, -0.048116, 1.051998]],
          "deutan": [[0.367322, 0.860646, -0.227968], [0.280085, 0.672501, 0.047413], [-0.011820, 0.042940, 0.968881]],
          "tritan": [[1.255528, -0.076749, -0.178779], [-0.078411, 0.930809, 0.147602], [0.004733, 0.691367, 0.303900]]}


def lab(colour, m):
    c = np.array([int(colour[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    c = np.clip(np.array(m) @ np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4), 0, 1)
    x = np.array([[.4124, .3576, .1805], [.2126, .7152, .0722], [.0193, .1192, .9505]]) @ c / (0.9505, 1, 1.089)
    f = np.where(x > 0.008856, np.cbrt(x), 7.787 * x + 16 / 116)
    return np.array([116 * f[1] - 16, 500 * (f[0] - f[1]), 200 * (f[1] - f[2])])


def closest(colours, m):
    return min(np.linalg.norm(lab(a, m) - lab(b, m)) for a, b in itertools.combinations(sorted(set(colours)), 2))


used = [c for _, c in M.CLASSES] + list(M.RING.values())
for name, m in VISION.items():
    check("colours are told apart, %s vision" % name, closest(used, m) >= 13)
check("(control) the two oranges of 3.1.1 would fail", closest(["#fdae61", "#fdae6b"], VISION["normal"]) < 13)

check("in the middle: the species and the length, not the sample", M.centre("sample_1", "Daucus carota", 150000), [r"$\mathit{Daucus\ carota}$", "150,000 bp"])
check("in the middle without a species: the sample, upright", [M.centre("NC_1.1", x, 150000)[0] for x in ("NC_1.1", "")], ["NC_1.1"] * 2)
for name, want in (("Solanum lycopersicum var. cerasiforme", r"$\mathit{Solanum\ lycopersicum}$ var. $\mathit{cerasiforme}$"), ("Panax ginseng", r"$\mathit{Panax\ ginseng}$"),
                   ("Panax sp.", r"$\mathit{Panax}$ sp."), ("Aus varius", r"$\mathit{Aus\ varius}$")):
    check("italics: %s" % name, M.scientific(name), want)
print()
print("%d checks, %d failed" % (RUN[0], len(FAIL)))
for f in FAIL:
    print("  FAILED: %s" % f)
sys.exit(1 if FAIL else 0)
