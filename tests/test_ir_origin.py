#!/usr/bin/env python3
"""The inverted repeat at the ends of the file, and with almost nothing between its copies.

Run directly: python3 tests/test_ir_origin.py   (needs blastn)
"""
import pathlib
import random
import sys
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from plastanno.identify import ir_detector as I                                # noqa: E402

n = bad = 0


def check(name, got, want):
    global n, bad
    n += 1
    if got != want:
        bad += 1
        print("  FAIL %s: got %r, expected %r" % (name, got, want))


random.seed(11)
rnd = lambda k: "".join(random.choice("ACGT") for _ in range(k))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
size = lambda iv, g: (iv[1] - iv[0]) % g or g
# the bases next to the repeats never pair, so the true ends are known
LSC, IR, SSC = "A" + rnd(30000) + "A", "C" + rnd(12000) + "C", "G" + rnd(8000) + "G"
G = LSC + IR + SSC + rc(IR)
L = len(G)


def sizes(seq):
    r = I.detect_ir_boundaries(seq)
    return {k: size(r[k], len(seq)) for k in r}


def bases(seq, iv):
    s, e = iv
    return seq[s:e] if s < e else seq[s:] + seq[:e]


WANT = {"LSC": len(LSC), "IRb": len(IR), "SSC": len(SSC), "IRa": len(IR)}
check("as deposited", sizes(G), WANT)
# the file begins k bases inside IRa, or ends k bases before its end
for k in (1, 7, 20, 60, 199, 201, 1500, 6000):
    for name, seq in (("begins", G[-k:] + G[:-k]), ("begins past", G[k:] + G[:k])):
        got = sizes(seq)
        check("%s %d bp from the end of IRa" % (name, k), got, WANT)
        r = I.detect_ir_boundaries(seq)
        check("  and the copies pair, %d" % k, bases(seq, r["IRb"]), rc(bases(seq, r["IRa"])))
for k in (5, 25):                                       # the inner ends
    cut = len(LSC) + len(IR) + k
    check("file cut %d bp inside the SSC" % k, sizes(G[cut:] + G[:cut]), WANT)
    cut = len(LSC) + len(IR) - k
    check("file cut %d bp inside IRb" % k, sizes(G[cut:] + G[:cut]), WANT)
check("the other strand", sizes(rc(G[-20:] + G[:-20])), WANT)

# a very short SSC: the two copies come back as one alignment of the stretch with itself
for k in (0, 1, 59):
    ssc = "".join("ACGA"[i % 4] for i in range(k))
    seq = LSC + IR + ssc + rc(IR)
    r = I.detect_ir_boundaries(seq)
    a, b = size(r["IRb"], len(seq)), size(r["IRa"], len(seq))
    check("SSC of %d bp: two copies, not one" % k, r["IRb"] != r["IRa"], True)
    check("SSC of %d bp: their length" % k, abs(a - len(IR)) <= 5 and abs(b - len(IR)) <= 5, True)
    check("SSC of %d bp: the four regions make the genome" % k, sum(size(v, len(seq)) for v in r.values()), len(seq))
    check("SSC of %d bp: the LSC" % k, abs(size(r["LSC"], len(seq)) - len(LSC)) <= 2, True)
# one base more in one of the copies: the middle of the stretch is no longer the middle of the genome
odd = LSC + IR + "ACGA" * 15 + rc(IR[:5000] + IR[5001:])
r = I.detect_ir_boundaries(odd)
check("copies that differ by one base, short SSC",
      [abs(size(r[k], len(odd)) - len(IR)) <= 3 for k in ("IRb", "IRa")], [True, True])
check("no region ends at 0", [k for c in (0, 20, 30002, 30022) for k, v in
                              I.detect_ir_boundaries(G[c:] + G[:c]).items() if v[1] == 0], [])
check("no repeat", I.detect_ir_boundaries(rnd(40000)), None)
print("%d checks, %d failed" % (n, bad))
sys.exit(bool(bad))
