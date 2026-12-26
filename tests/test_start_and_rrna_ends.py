"""Start codons of single-exon CDS (settle_start) and the ends of rrn16 and rrn4.5 (anchor_rrna_ends)."""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from plastanno.core.feature import Feature                                    # noqa: E402
from plastanno.annotate.special_cases import settle_start                      # noqa: E402
from plastanno.identify.engine_a import RRNA_ENDS, anchor_rrna_ends            # noqa: E402
n = bad = 0
def check(name, ok, info=""):
    global n, bad
    n += 1; bad += not ok
    print("  %s %s%s" % ("ok  " if ok else "FAIL", name, "" if ok else "  " + str(info)))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
random.seed(5); rnd = lambda k: "".join(random.choice("ACGT") for _ in range(k))
FAR = rnd(1500)

print("1. start codons")
def run(gene, before, first, after, body=60, **kw):
    """before / first / after: codons round the called start. Both strands and across the origin."""
    cds = first + after + "GCT" * body + "TAA"; g = FAR + "TAA" + before + cds + FAR; s = len(FAR) + 3 + len(before); e = s + len(cds); out = []
    for mode in ("+", "-", "origin"):
        if mode == "+": G, a, b, st = g, s, e, 1
        elif mode == "-": G, a, b, st = rc(g), len(g) - e, len(g) - s, -1
        else:
            k = s + 30; G, a, b, st = g[k:] + g[:k], len(g) - 30, e - k, 1
        f = Feature(gene_name=gene, gene_type=kw.get("t", "CDS"), start=a, end=b, strand=st, engine="A",
                    exons=[(a, b)] if a < b else [(0, b), (a, len(G))])
        f.is_pseudogene = kw.get("pseudo", False)
        r = settle_start(f, G); L = len(G)
        q = G[f.start:f.end] if f.start < f.end else G[f.start:] + G[:f.end]
        q = q if st == 1 else rc(q); arcs = [(f.start, f.end)] if f.start < f.end else [(0, f.end), (f.start, L)]
        out.append((r, q[:3], q[-3:], len(q) % 3, sorted(f.exons) == arcs))
    return out
def want(shift, codon): return [(shift, codon, "TAA", 0, True)] * 3
C = "GCA"
x = run("rps18", "ATG" + C * 5, "TTT", C * 3); check("TTT goes to the ATG upstream", x == want(-6, "ATG"), x)
x = run("matK", C * 4, "ATA", C * 2 + "ATG"); check("ATA goes to the ATG downstream", x == want(3, "ATG"), x)
x = run("matK", "ATG" + C, "ATA", C + "ATG"); check("equal distance: the upstream one", x == want(-2, "ATG"), x)
x = run("matK", "ATG" + C + "TAG" + C, "ATA", C * 9); check("an ATG behind a stop is not taken", x == want(0, "ATA"), x)
x = run("matK", C, "ATA", C * 40 + "ATG", body=20); check("never gives up more than a third of the gene", x == want(0, "ATA"), x)
x = run("cemA", "ATG", "GTG", "ATG"); check("GTG is left alone", x == want(0, "GTG"), x)
x = run("rpl23", "ATG", "ACG", "ATG"); check("ACG is left alone", x == want(0, "ACG"), x)
x = run("ndhC", "ATG", "ATG", "ATG"); check("an ATG start of another gene is left alone", x == want(0, "ATG"), x)
x = run("ycf1", C, "GTG", "ATG"); check("ycf1: GTG gives way to the ATG after it", x == want(1, "ATG"), x)
x = run("ycf1", "ATG", "GTG", C * 12); check("ycf1: GTG stays when no ATG follows", x == want(0, "GTG"), x)
x = run("rps19", C, "GTG", "ATG"); check("rps19 keeps its GTG", x == want(0, "GTG"), x)
for g in ("rpoC2", "accD"):
    x = run(g, "ATG" + C * 3, "ATG", C); check(g + ": of two close ATGs, the one found is kept", x == want(0, "ATG"), x)
    x = run(g, "ATG" + C * 3, "ATA", C); check(g + ": a codon that starts nothing is still replaced", x == want(-4, "ATG"), x)
x = run("rps18", "ATG", "TTT", C, pseudo=True); check("a pseudogene is left alone", x == want(0, "TTT"), x)

print("2. rRNA ends")
for gene, (a5, a3) in sorted(RRNA_ENDS.items()):
    body = a5 + rnd(300) + a3; g = FAR + body + FAR; s, e = len(FAR), len(FAR) + len(body); G2 = rc(g); L = len(g)
    def call(G, x, y, st, name=gene):
        f = Feature(gene_name=name, gene_type="rRNA", start=x, end=y, strand=st, engine="A"); return anchor_rrna_ends(f, G), f.start, f.end
    check(gene + ": both ends brought back, plus strand", call(g, s - 1, e + 2, 1) == ((1, -2), s, e), call(g, s - 1, e + 2, 1))
    check(gene + ": minus strand", call(G2, L - e - 2, L - s + 1, -1) == ((1, -2), L - e, L - s), call(G2, L - e - 2, L - s + 1, -1))
    k = s + 100; h = g[k:] + g[:k]; check(gene + ": across the origin", call(h, L - 101, e - k + 2, 1) == ((1, -2), L - 100, e - k), call(h, L - 101, e - k + 2, 1))
    check(gene + ": right ends stay", call(g, s, e, 1) == ((0, 0), s, e))
    m = FAR + rnd(20) + body[20:] + FAR; check(gene + ": an end without the conserved bases stays", call(m, s - 1, e + 2, 1) == ((0, -2), s - 1, e), call(m, s - 1, e + 2, 1))
    check("rrn23 is not touched", call(g, s - 1, e + 2, 1, "rrn23") == ((0, 0), s - 1, e + 2))
print("%d checks, %d failed" % (n, bad)); sys.exit(bad > 0)
