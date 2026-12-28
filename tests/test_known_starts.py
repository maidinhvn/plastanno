"""The starts of ndhB, psbC and rps18 (settle_start): where experiments found them, on both strands and across the origin."""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from plastanno.core.feature import Feature                                    # noqa: E402
from plastanno.core.coords import extract                                      # noqa: E402
from plastanno.core.finalize import _populate_proteins, start_needs_editing    # noqa: E402
from plastanno.core.reconcile import SPECIAL_START_CODONS                      # noqa: E402
from plastanno.annotate.special_cases import settle_start, _has_start          # noqa: E402
n = bad = 0
def check(name, ok, info=""):
    global n, bad
    n += 1; bad += not ok
    print("  %s %s%s" % ("ok  " if ok else "FAIL", name, "" if ok else "  " + str(info)))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
random.seed(7); FAR = "".join(random.choice("ACGT") for _ in range(1500))
AA = dict(C="TGT", M="ATG", K="AAA", A="GCT", F="TTC", H="CAC", L="CTT", V="GTG", E="GAA", T="ACC", N="AAT", G="GGT", I="ATT", W="TGG", Q="CAA", D="GAT", S="AGT", R="CGA", Y="TAT", P="CCA", X="TAA")
cod = lambda p: "".join(AA[x] for x in p)

def run(gene, before, protein, intron=0, pseudo=False, body=90):
    """before: residues before the called start (X = stop); protein: residues from it. -> [(shift, first ten residues' codons, stop kept, second exon kept)] on +, -, origin"""
    ex1 = cod(protein) + "GCT" * body; ex2 = "GCA" * 80 + "TAA"; gap = "GTGCG" + "T" * (intron - 8) + "TAC" if intron else ""
    g = FAR + cod("X" + before) + ex1 + gap + ex2 + FAR; s = len(FAR) + 3 + 3 * len(before); e1 = s + len(ex1); s2 = e1 + len(gap); e = s2 + len(ex2); out = []; full = ex1 + ex2
    for mode in ("+", "-", "origin"):
        L = len(g); iv = [(s, e1), (s2, e)] if intron else [(s, e)]
        if mode == "+": G, st = g, 1
        elif mode == "-": G, st, iv = rc(g), -1, sorted((L - b, L - a) for a, b in iv)
        else:
            k = s + 33; G, st = g[k:] + g[:k], 1; iv = [(a - k, b - k) for a, b in iv]; iv = sorted([(0, iv[0][1]), (L + iv[0][0], L)] + iv[1:])
        if mode == "origin": a, b = s - k + L, e - k
        else: a, b = iv[0][0], iv[-1][1]
        f = Feature(gene_name=gene, gene_type="CDS", start=a, end=b, strand=st, engine="A", exons=list(iv)); f.is_pseudogene = pseudo
        if intron: f.has_intron = True
        r = settle_start(f, G); q = extract(G, f, L)
        whole = cod(before)[3 * r:] + full if r < 0 else full[3 * r:]
        out.append((r, q == whole if r >= 0 else q == cod(before)[len(before) * 3 + 3 * r:] + full, q[:3]))
    return out
want = lambda shift, codon="ATG": [(shift, True, codon)] * 3

print("1. ndhB: the second ATG, MKAFHLLLF")
LEAD = "MIWHVQNENFILDSTRIF"
for i in (0, 700):
    t = " (with its intron)" if i else " (one exon)"
    x = run("ndhB", "", LEAD + "MKAFHLLLFDGS", i); check("18 codons on" + t, x == want(18), x)
    x = run("ndhB", "", "MKAFHLLLFDGS", i); check("already there: nothing moves" + t, x == want(0), x)
    x = run("ndhB", "MKAFHLLLFDGS", "IFGLIL", i); check("found upstream too" + t, x == want(-12), x)
x = run("ndhB", "", LEAD + "MKEFHLPLFDGS", 700); check("two residues may differ", x == want(18), x)
x = run("ndhB", "", LEAD + "MKEFNLPLFDGS", 700); check("three may not: the start stays", x == want(0), x)
x = run("ndhB", "", "MIXHVQNENFILDSTRIFMKAFHLLLF", 700); check("a stop in between does not matter", x == want(18), x)
x = run("ndhB", "MKAFHLLLFXGS", "MFGLIL", 700); check("upstream a stop is not crossed", x == want(0), x)
x = run("ndhB", "", "MIXHVQNMNFILDSTRIF", 700); check("without the motif: behind the early stop, as in 3.2.1", x == want(7), x)
x = run("ndhB", "", "MKLELDMFFLYGSTILPEC", 700); check("Marchantia: nothing moves", x == want(0), x)
x = run("ndhB", "", LEAD + "MKAFHLLLFMKEFHLPLF", 700); check("of two the one that fits best", x == want(18), x)
x = run("ndhB", "", "M" + "A" * 40 + "MKAFHLLLF", 700); check("41 codons on is too far", x == want(0), x)
x = run("ndhB", "", LEAD + "MKAFHLLLF", 700, pseudo=True); check("a pseudogene is left alone", x == want(0), x)
x = run("ndhA", "", LEAD + "MKAFHLLLF", 700); check("only ndhB", x == want(0), x)

print("2. psbC: the GTG of VETLFNG")
x = run("psbC", "", "MKTLYSLRRFYPVETLFNGTLA"); check("12 codons on", x == want(12, "GTG"), x)
x = run("psbC", "", "TKTLYSPRRFYPVETLFNGTLS"); check("also from the ACG of ferns", x == want(12, "GTG"), x)
x = run("psbC", "MKTLYSLRRFYP", "VETLFNGTLA"); check("already there: nothing moves", x == want(0, "GTG"), x)
x = run("psbC", "", "MKTLYSLRRFYPVEMRFNGTLA"); check("two residues may differ", x == want(12, "GTG"), x)
x = run("psbC", "", "MKTLYSLRRFYPVEMRFAGTLA"); check("three may not", x == want(0), x)
x = run("psbC", "", "MKTLYSLRRFVPVETLFNGTLA"); check("of two GTG the one with the right residues", x == want(12, "GTG"), x)
x = run("psbC", "", "MKTLYSLRRFYPAETLFNGTLA"); check("another codon there: the ATG stays", x == want(0), x)
def protein(g, seq):
    f = Feature(gene_name=g, gene_type="CDS", start=0, end=len(seq), strand=1, engine="A", exons=[(0, len(seq))]); _populate_proteins([f], seq); return f.protein, _has_start(f, seq)
g = cod("VETLFNG") + "TAA"; check("its protein begins with M, and it is not a copy without a start", protein("psbC", g) == ("METLFNG", True), protein("psbC", g))
check("in another gene GTG is read as V", protein("psbD", g)[0] == "VETLFNG", protein("psbD", g))
check("no RNA editing is written for it", not start_needs_editing("psbC", "GTG"))
check("the steps that search and complete do not know it", "psbC" not in SPECIAL_START_CODONS)

print("3. rps18: the ATG before the repeats of the grasses")
REP = "MYTSKQ" + "PFRKSKQ" * 7 + "RIGPGDRIDYRN"
x = run("rps18", REP, "MSLINRFISEQ"); check("from the inner Met", x == want(-len(REP)), x)
for miss in (31, 40):
    x = run("rps18", REP[:-miss], (REP[-miss:] + "MSLINRFISEQ")); check("from a codon %d before the inner Met" % miss, x == want(-(len(REP) - miss)), x)
x = run("rps18", "", "MDKSKRLFLKSKRSFRRRLPPIQSGDRIDYRNMSLISRFISEQ"); check("a start before it stays", x == want(0), x)
x = run("rps18", "KRLFLKSKRSFRRRLPPIQSGDRIDYRN", "MSLISRFISEQ"); check("no ATG before it: stays", x == want(0), x)
x = run("rps18", "MYTSKQXPFRKSKQRIDYRN", "MSLINRFISEQ"); check("a stop is not crossed", x == want(0), x)
x = run("rps18", "M" + "K" * 74 + "YRN", "MSLIGRF"); check("78 codons is too far", x == want(0), x)
x = run("rps18", "M" + "K" * 64, "FKKRFISEQ"); check("the longer reach is for the inner Met only", x == want(0, "TTC"), x)
x = run("rps18", "M" + "K" * 58, "FKKRFISEQ"); check("another codon: the ATG within 60, as in 3.2.1", x == want(-59), x)
x = run("rps18", "MKTAYSH", "MGLINRFISEQ"); check("another ATG than the inner Met stays", x == want(0), x)
x = run("rps14", REP[20:], "MSLINRFISEQ"); y = run("rps14", "M" + REP[20:], "MSLINRFISEQ"); z = run("rps18", "M" + REP[20:], "MSLINRFISEQ")
check("only rps18", (x, y, z) == (want(0), want(0), want(20 - len(REP) - 1)), (x, y, z))
print("%d checks, %d failed" % (n, bad)); sys.exit(bad > 0)
