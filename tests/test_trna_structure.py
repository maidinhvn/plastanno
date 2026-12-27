"""Two tRNA boundaries that are decided by the structure of the tRNA.

1. trnI-GAU: the junction that leaves a 7-nt anticodon loop closed by five pairs, not the
   exon length that most of the sampled donors carry. Before 3.2.0 one and the same sequence was
   cut after 37 or after 42 bases.
2. trnH-GUG: the 5' end takes in the encoded G at position -1, once, and only when it is there.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from plastanno.core.feature import Feature                                    # noqa: E402
from plastanno.identify import intron_refine as I, trna_hybrid as H            # noqa: E402
n = bad = 0
def check(name, ok, info=""):
    global n, bad
    n += 1; bad += not ok
    print("  %s %s%s" % ("ok  " if ok else "FAIL", name, "" if ok else "  " + str(info)))

print("1. the junction of trnI-GAU")
E1, X, E2 = "GGGCTATTAGCTCAGTGGTAGAGCGCGCCCCTGATAA", "TTGCG", "GGGCGAGGTCTCTGGTTCAAGTCCAGGATGGCCCA"
win = "A" * 50 + E1 + X + "TCGTTGTGCC" + "ACGTTGCA" * 60 + "ATTTACTTCAC" + E2 + "T" * 50
a, b = 50 + 37, win.index(E2)
long_ = (1.9, (50, a + 5), (b, b + 35)); short = (1.9, (50, a), (b, b + 35))
P = [long_] * 14 + [short] * 6
def settle(P, w=win, st=1, gene="trnI-GAU"): return I._settle_junction(I._vote(P), P, w, st, gene)
check("most donors say 42 and the vote follows them", I._vote(P)[0] == (50, a + 5), I._vote(P))
check("the junction is moved to 37, which folds", settle(P) == [(50, a), (b, b + 35)], settle(P))
L = len(win); flip = lambda p: (p[0], (L - p[2][1], L - p[2][0]), (L - p[1][1], L - p[1][0]))
check("the same on the other strand", settle([flip(p) for p in P], I._rc(win), -1) == [(L - b - 35, L - b), (L - a, L - 50)])
check("no donor proposes 37: nothing is invented", settle([long_] * 20) == [(50, a + 5), (b, b + 35)])
check("trnG-UCC, with its intron elsewhere, keeps the vote", settle(P, gene="trnG-UCC") == I._vote(P))
check("five pairs with the right exon 1, none with the long one",
      (I._anticodon_stem(E1, E2, "GAT"), I._anticodon_stem(E1 + X, E2, "GAT")) == (5, 0))

four = win.replace(E2, "A" + E2[1:])                       # one pair less: 4, as in trnV-UAC
check("a stem of four pairs is enough to move it",
      (I._anticodon_stem(E1, "A" + E2[1:], "GAT"), settle(P, four)) == (4, [(50, a), (b, b + 35)]), settle(P, four))
# trnL-UAA of a fern (NC_035843.1): CAA in the DNA, UAA after editing. A TAA that lies 15 bases further
# has a chance stem of three pairs; 3.2.0 moved the junction there and made a tRNA of 99 bases.
F1, FX, F2 = "GGGGATATGGCGGAATGGTAGACGCAGCGGACTC", "AACCAGATTGAGCCT", "AAAATCCGTTGGTTCACAGGACCGTGAGGGTTCGACTCCCTCTATCCCCA"
fern = "A" * 50 + F1 + FX + "GGGTATGGAGACGTATC" + "ACGTTGCA" * 60 + "AGTTGCAGTAGAACG" + F2 + "T" * 50
c, d = 50 + len(F1), fern.index(F2)
FP = [(1.9, (50, c), (d, d + len(F2)))] * 14 + [(1.9, (50, c + 15), (d, d + len(F2)))] * 6
check("the case is as described: no pair, and three by chance",
      (I._anticodon_stem(F1, F2, "TAA"), I._anticodon_stem(F1 + FX, F2, "TAA")) == (0, 3))
check("a chance stem of three pairs moves nothing", settle(FP, fern, gene="trnL-UAA") == I._vote(FP) and I._vote(FP)[0] == (50, c))

print("2. the G at -1 of tRNA-His")
HIS = "GCGGATGTAGCCAAGTGGATCAAGGCAGTGGATTGTGAATCCACCATGCGCGGGTTCAATTCCCGTCGTTCGCC"
def call(g, s, e, st):
    f = Feature(gene_name="trnH-GUG", gene_type="tRNA", start=s, end=e, strand=st, engine="B")
    k = H.include_his_g1([f], g); return k, f
g = "ATATG" + HIS + "CATTT"; k = len(HIS)
r, f = call(g, 5, 5 + k, 1); check("plus strand: one base earlier", (r, f.start, f.end) == (1, 4, 5 + k), (r, f.start, f.end))
check("a second pass adds nothing", H.include_his_g1([f], g) == 0 and f.start == 4)
q = H._rc(g); r, f = call(q, 5, 5 + k, -1); check("minus strand: the higher end moves", (r, f.start, f.end) == (1, 5, 6 + k), (r, f.start, f.end))
r, f = call("ATATA" + HIS + "CATTT", 5, 5 + k, 1); check("no G there: left alone", (r, f.start) == (0, 5))
r, f = call(g, 6, 5 + k, 1); check("a call that does not start at base 1 is left alone", (r, f.start) == (0, 6))
r, f = call(HIS + "CATTT", 0, k, 1); check("at position 1 of the sequence: left alone", (r, f.start) == (0, 0))
f = Feature(gene_name="trnN-GUU", gene_type="tRNA", start=5, end=5 + k, strand=1, engine="B")
check("no other tRNA is touched", H.include_his_g1([f], g) == 0 and f.start == 5)
print("%d checks, %d failed" % (n, bad)); sys.exit(bad > 0)
