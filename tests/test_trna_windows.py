"""tRNAscan-SE around the known tRNAs gives the calls of a whole-genome scan.

run_trnascan_windows replaced two scans of the whole genome. What could go wrong is the way
back: window -> genome, on either strand, across the origin, and on both copies of the IR.
Part 1 checks that with a stub in place of the program. Part 2 runs the real program on a small
circle, windows against whole circle; it is skipped, and says so, when tRNAscan-SE is absent.
"""
import os, random, shutil, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from plastanno.core.feature import Feature                                    # noqa: E402
from plastanno.identify import trna_hybrid as H                               # noqa: E402

n = bad = 0
def check(name, ok, info=""):
    global n, bad
    n += 1; bad += not ok
    print("  %s %s%s" % ("ok  " if ok else "FAIL", name, "" if ok else "  " + str(info)))

random.seed(3)
rnd = lambda k: "".join(random.choice("ACGT") for _ in range(k))
# four intron-free chloroplast tRNAs of Nicotiana type
T = {"trnQ-UUG": "TGGGGCGTGGCCAAGTGGTAAGGCAACGGGTTTTGGTCCCGCTATTCGGAGGTTCGAATCCTTCCGTCCCAG",
     "trnD-GUC": "GGGATTGTAGTTCAATTGGTCAGAGCACCGCCCTGTCAAGGCGGAAGCTGCGGGTTCGAGCCCCGTCAGTCCCG",
     "trnN-GUU": "TCCTCAGTAGCTCAGTGGTAGAGCGGTCGGCTGTTAACTGACTGGTCGTAGGTTCGAATCCTACTTGGGGAG",
     "trnW-CCA": "GCGCTCTTAGTTCAGTTCGGTAGAACGTGGGTCTCCAAAACCCGATGTCGTAGGTTCAAATCCTACAGAGCGTG"}
def tr(g, s, e, st): return Feature(gene_name=g, gene_type="tRNA", start=s, end=e, strand=st, engine="B")

# a circle: Q forward, D reverse, N in both IR copies, W across the origin
half = 30
w = T["trnW-CCA"]; ir = rnd(300) + T["trnN-GUU"] + rnd(300)
g = w[half:] + rnd(500); F = []
F.append(tr("trnQ-UUG", len(g), len(g) + len(T["trnQ-UUG"]), 1)); g += T["trnQ-UUG"] + rnd(600)
F.append(tr("trnD-GUC", len(g), len(g) + len(T["trnD-GUC"]), -1)); g += H._rc(T["trnD-GUC"]) + rnd(400)
F.append(tr("trnN-GUU", len(g) + 300, len(g) + 300 + len(T["trnN-GUU"]), 1)); g += ir + rnd(700)
F.append(tr("trnN-GUU", len(g) + 300, len(g) + 300 + len(T["trnN-GUU"]), -1)); g += H._rc(ir) + rnd(500) + w[:half]
L = len(g); F.append(tr("trnW-CCA", L - half, len(w) - half, 1))
def arcs(f): return [(f.start, f.end)] if f.start < f.end else [(0, f.end), (f.start, L)]
want = sorted((tuple(arcs(f)), f.strand) for f in F)
# The inventory is not where the calls are: ARAGORN is often off by a base or two at one end.
# Moving the known ends makes the windows lopsided, so a mirrored window that is read the
# wrong way round shows.
for f, d in zip(F[:4], ((-2, 0), (0, 3), (-2, 0), (0, 2))):
    f.start += d[0]; f.end += d[1]
got_set = lambda hits: sorted((tuple(h["arcs"]), h["strand"]) for h in hits)

print("1. window -> genome, with a stub that finds the planted tRNA in each window")
seen = []
def stub(fasta, out, tag):
    rows = []
    for rec in open(fasta).read().split(">")[1:]:
        name, s = rec.split("\n")[:2]; seen.append(s)
        for t in T.values():
            for q, fwd in ((t, True), (H._rc(t), False)):
                i = s.find(q)
                if i >= 0:
                    b, e = (i + 1, i + len(q)) if fwd else (i + len(q), i + 1)
                    rows.append("%s\t1\t%d\t%d\tXxx\tNNN\t0\t0\t70.0\n" % (name, b, e))
    open(out, "w").writelines(rows)
real, req = H._trnascan, H.require_trnascan
H._trnascan, H.require_trnascan = stub, lambda: None
try:
    hits = H.run_trnascan_windows(g, F)
    check("every tRNA comes back at its own place and strand", got_set(hits) == want, (got_set(hits), want))
    check("the two IR copies are scanned once", len(seen) == len(F) - 1, len(seen))
    check("only windows are scanned", sum(map(len, seen)) < 0.4 * L, (sum(map(len, seen)), L))
    seen.clear()
    intron = Feature(gene_name="trnA-UGC", gene_type="tRNA", start=50, end=900, strand=1, engine="B", exons=[(50, 88), (865, 900)])
    check("an intron-bearing tRNA is not scanned, and no tRNA means no run", H.run_trnascan_windows(g, [intron]) == [] and not seen, len(seen))
    def broken(*a): raise H.TrnascanUnavailable("x")
    H._trnascan = broken
    try: H.run_trnascan_windows(g, F); check("a failing tRNAscan-SE stops the run", False)
    except H.TrnascanUnavailable: check("a failing tRNAscan-SE stops the run", True)
finally:
    H._trnascan, H.require_trnascan = real, req

print("2. the real program, windows against the whole circle")
if shutil.which("tRNAscan-SE"):
    a = H.run_trnascan_windows(g, F); b = H.run_trnascan_circular(g)
    k = lambda X: sorted((tuple(h["arcs"]), h["strand"], h["aa"], h["anticodon"], h["score"]) for h in X)
    check("same arcs, strand, amino acid, anticodon and score", k(a) == k(b), (k(a), k(b)))
    check("the five planted tRNAs are among them", len(a) == len(F), len(a))
else:
    print("  SKIPPED: tRNAscan-SE is not on PATH")
print("%d checks, %d failed" % (n, bad)); sys.exit(bad > 0)
