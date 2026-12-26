"""Both exons of a tRNA called as one piece (recover_exon_pair), first exons (settle_start), and the rps12 references."""
import os, random, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from plastanno.core.feature import Feature                                    # noqa: E402
from plastanno.annotate import special_cases as S                              # noqa: E402
from plastanno.identify import intron_refine as I                              # noqa: E402
n = bad = 0
def check(name, ok, info=""):
    global n, bad
    n += 1; bad += not ok
    print("  %s %s%s" % ("ok  " if ok else "FAIL", name, "" if ok else "  " + str(info)))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
random.seed(11); rnd = lambda k: "".join(random.choice("ACGT") for _ in range(k))
FAR = rnd(6000)

print("1. both exons of trnG-UCC")
E1, E2 = "GCGGGTATAGTTTAGTGGTAAAA", "CCCTAGCCTTCCAAGCTAACGATGCGGGTTCGATTCCCGCTACCCGCT"
tmp = tempfile.mkdtemp(); db = os.path.join(tmp, "x.fasta")
with open(db, "w") as fh:
    for x in ("trnG-UCC", "trnG-GCC"):
        for i in range(12): fh.write(">NC_%06d_%s_e1\n%s\n>NC_%06d_%s_e2\n%s\n" % (i, x, E1, i, x, E2))
def locus(intron, e1=E1, e2=E2):
    g = FAR + e1 + intron + e2 + FAR; s = len(FAR); m = s + len(e1) + len(intron); return g, [(s, s + len(e1)), (m, m + len(e2))]
def trna(a, b, st, name="trnG-UCC", ex=None):
    return Feature(gene_name=name, gene_type="tRNA", start=a, end=b, strand=st, engine="B", exons=ex or [(a, b)])
def rec(g, fs): return I.recover_exon_pair(fs, g, db, len(g))
MOTIF = "GTGCG" + rnd(690) + "TATAAC"; OTHER = "GGGTG" + rnd(690) + "TATAAC"
g, pair = locus(MOTIF); L = len(g); x2 = pair[1]
f = trna(x2[0] - 28, x2[1], -1); r = rec(g, [f])
check("a call on the wrong strand becomes the pair", r == (1, []) and (f.exons, f.strand, f.start, f.end, f.has_intron) == (pair, 1, pair[0][0], pair[1][1], True), (r, f.exons, f.strand))
h = rc(g); f = trna(L - x2[1], L - x2[0] + 28, 1); r = rec(h, [f]); back = [(L - e, L - s) for s, e in pair[::-1]]
check("the same on the other strand", r == (1, []) and (f.exons, f.strand) == (back, -1), (r, f.exons, f.strand))
f = trna(x2[0], x2[1], 1); r = rec(g, [f]); check("a call of exon 2 alone gains exon 1", r[0] == 1 and f.exons == pair, f.exons)
f, p = trna(x2[0] - 28, x2[1], -1), trna(pair[0][0], pair[1][1], 1, ex=list(pair)); fs = [f, p]; r = rec(g, fs)
check("a false call beside the pair is dropped", r == (0, [f]) and fs == [p] and p.exons == pair, (r, fs))
g2, p2 = locus(OTHER); f = trna(p2[1][0], p2[1][1], -1); r = rec(g2, [f]); check("another donor is accepted when the exons fit base for base", r[0] == 1 and f.exons == p2, f.exons)
def mutate(s, k): return "".join("ACGT"[("ACGT".index(c) + 1) % 4] if i in k else c for i, c in enumerate(s))
m1, m2 = mutate(E1, (8, 14)), mutate(E2, (12, 24, 33))
g3, p3 = locus(MOTIF, m1, m2); f = trna(p3[1][0], p3[1][1], -1); r = rec(g3, [f]); check("a looser fit is accepted with GTGYG...AY", r[0] == 1 and f.exons == p3, (r, f.exons))
g3, p3 = locus(OTHER, m1, m2); f = trna(p3[1][0], p3[1][1], -1); r = rec(g3, [f]); check("a looser fit without the motif is refused", r == (0, []) and len(f.exons) == 1, f.exons)
f = trna(3000, 3072, 1); r = rec(g, [f]); check("no exons near by: the call stays as it was", r == (0, []) and f.exons == [(3000, 3072)], f.exons)
f = trna(pair[0][1] + 200, pair[0][1] + 270, 1); r = rec(g, [f]); check("a call that touches neither exon stays", r == (0, []) and len(f.exons) == 1, f.exons)
f = trna(x2[0], x2[1], 1, name="trnG-GCC"); r = rec(g, [f]); check("trnG-GCC is not touched", r == (0, []) and len(f.exons) == 1, f.exons)
f = trna(pair[0][0], pair[1][1], 1, ex=list(pair)); r = rec(g, [f]); check("a pair is not touched", r == (0, []) and f.exons == pair and not f.notes, f.notes)
k = pair[0][1] + 300; g4 = g[k:] + g[:k]; f = trna(x2[0] - k, x2[1] - k, -1); r = rec(g4, [f]); check("a gene across the origin is left alone", r == (0, []) and len(f.exons) == 1, f.exons)

print("2. the start of a gene with introns")
C = "GCA"
def run(gene, before, first, after, st=1, **kw):
    ex1 = first + after + C * 30; it = "GTGCG" + rnd(300) + "CTAC"; ex2 = C * 40 + "TAA"
    g = FAR + "TAA" + before + ex1 + it + ex2 + FAR; s = len(FAR) + 3 + len(before); a = [(s, s + len(ex1)), (s + len(ex1) + len(it), s + len(ex1) + len(it) + len(ex2))]
    if st == -1: g = rc(g); a = [(len(g) - e, len(g) - b) for b, e in a[::-1]]
    f = Feature(gene_name=gene, gene_type="CDS", start=a[0][0], end=a[1][1], strand=st, engine="A", exons=list(a)); f.exon_strands = kw.get("es", [])
    d = S.settle_start(f, g); o = 3 * d
    w = [(a[0][0] + o, a[0][1]), a[1]] if st == 1 else [a[0], (a[1][0], a[1][1] - o)]
    return d, g[f.exons[0][0]:][:3] if st == 1 else rc(g[f.exons[1][1] - 3:f.exons[1][1]]), f.exons == w and (f.start, f.end) == (w[0][0], w[1][1])
for st in (1, -1):
    t = " (%s strand)" % "-+"[st > 0]
    x = run("ndhA", "ATG" + C, "ATT", C * 5, st); check("ndhA: ATT goes to the ATG before it" + t, x == (-2, "ATG", True), x)
    x = run("ndhA", C, "ATC", C * 2 + "ATG", st); check("ndhA: or to the one after it" + t, x == (3, "ATG", True), x)
    x = run("rpl2", "ACG" + C * 21, "AAA", C * 5, st); check("rpl2: AAA goes to the ACG 22 codons before it" + t, x == (-22, "ACG", True), x)
x = run("ndhA", "ACG" + C, "ATT", C * 5); check("ACG is no start for ndhA", x == (0, "ATT", True), x)
x = run("ndhA", "ATG" + C, "ATG", C); check("an ATG start stays", x == (0, "ATG", True), x)
x = run("ndhB", "ATG" + C, "GTG", C); check("GTG stays", x == (0, "GTG", True), x)
x = run("ndhA", "ATG" + C + "TAG", "ATT", C * 5); check("an ATG behind a stop is not taken", x == (0, "ATT", True), x)
x = run("ndhA", "ATG" + C, "ATT", C * 5, es=[1, 1]); check("a trans-spliced gene is left alone", x == (0, "ATT", True), x)

print("3. petN")
def petn(before, seq):
    g = FAR + "TAA" + before + seq + "GCTTGGGCTGCTTTAATGGTAGTCTTTACATTTTCCCTTTCACTCGTAGTATGGGGAAGAAGTGGACTCTAG" + FAR; s = len(FAR) + 3 + len(before); e = g.index("TAG", g.index("GTGGACTC")) + 3
    f = Feature(gene_name="petN", gene_type="CDS", start=s, end=e, strand=1, engine="B", exons=[(s, e)]); return S.settle_start(f, g), g[f.start:f.start + 9]
x = petn("", "ATGCACATGGATATAGTAAGTCTC"); check("the ATG of MDIVSLAW, two codons on", x == (2, "ATGGATATA"), x)
x = petn("ATGCAC", "ATGGATATAGTAAGTCTC"); check("MDIVSLAW stays", x == (0, "ATGGATATA"), x)
x = petn("", "ATGGATATGGATATAGTAAGTCTC"); check("the first of two that fit", x == (0, "ATGGATATG"), x)
x = petn("", "ATGCACATGAAAATAGTAAGTCTC"); check("another ATG is not taken", x == (0, "ATGCACATG"), x)

print("4. rps12")
GOOD = "MPTIKQLIRNTRQPIRNVTKSPALRGCPQRRGTCTRVYTITPKKPNSALRKVARVRLTSGFEITAYIPGIGHNLQEHSVVLVRGGRVKDLPGVRYHIVRGTLDAVGVKDRQQGRSKYGVKKPK"
BAD = GOOD[:39] + GOOD[41:]; LONG = GOOD[:38] + "FSTI" + GOOD[38:]
def refs(*seqs):
    d = tempfile.mkdtemp()
    for i, s in enumerate(seqs):
        with open(os.path.join(d, "rps12.fasta"), "a") as fh: fh.write(">r%d\n%s\n" % (i, s))
    return S._load_rps12_refs(d)
check("the test protein has PKKPN at residue 42", GOOD.index("PKKPN") == 41)
check("references with residues lost or added at the junction are not used", refs(BAD, GOOD, LONG) == [GOOD], [len(x) for x in refs(BAD, GOOD, LONG)])
check("PRKPN counts as well", refs(GOOD.replace("PKKPN", "PRKPN"), BAD) == [GOOD.replace("PKKPN", "PRKPN")])
check("with none left, all are used", refs(BAD, LONG) == [BAD, LONG])
COD = dict(zip("ARNDCQEGHILKMFPSTWYV", "GCT CGT AAT GAT TGT CAA GAA GGT CAT ATT CTT AAA ATG TTT CCT TCT ACT TGG TAT GTT".split()))
nt = "".join(COD[a] for a in GOOD) + "TAA"; a1, a2 = nt[:114], nt[114:346]; a3 = nt[346:]
it = "GTGCGT" + ("ACCTTA" * 90) + "CTAC"
def recon(shift, st=1, donor=it, two=a2):
    ir = FAR[:2000] + two + donor + a3 + FAR[2000:4000]; g = FAR + "TAA" + a1 + "GTGCGT" + ir; e = len(FAR) + 3; o = e + 114 + 6 + 2000
    want = [(o, o + len(two)), (o + len(two) + len(donor), o + len(two) + len(donor) + len(a3))]
    if st == -1:
        L = len(g); r = S._reconstruct_rps12_copy(rc(g), (L - e - 114, L - e, -1), -1, L - o - shift, [GOOD]); want = [(L - b, L - a) for a, b in want]
    else: r = S._reconstruct_rps12_copy(g, (e, e + 114, 1), 1, o + shift, [GOOD])
    return r is not None and [tuple(r[1]), tuple(r[2])] == want
check("the test gene is 372 + 3 bases", len(nt) == 3 * len(GOOD) + 3)
for sh in (0, 6, -18, -30): check("exon 2 found from a hit %+d bases off" % sh, recon(sh))
check("exon 2 found on the other strand", recon(-18, -1))
# A GT four bases on, with an exon 3 of its own that reads like the reference, against a real exon 3
# with three residues changed: the protein of the wrong model is 0.01 closer to the reference.
decoy = "ACCTTA" * 33 + "CTAC" + "T" + nt[348:] + "CTTACC" * 30 + "CTAC"
real3, a3 = a3, a3[:4] + COD["W"] + COD["W"] + COD["W"] + a3[13:]
check("the donor GTGYG is preferred to another GT that fits as well", recon(0, donor="GTGCGT" + decoy))
check("any GT is used where there is no GTGYG", recon(0, donor="GTACGT" + "ACCTTA" * 90 + "CTAC"))
print("%d checks, %d failed" % (n, bad)); sys.exit(bad > 0)
