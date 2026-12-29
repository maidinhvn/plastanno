#!/usr/bin/env python3
"""Gene ends against related plastomes: annotate/relatives.py, annotate/settle_ends.py, core/flags.py,
and the codons that RNA editing changes, in every output that names them.

A small table of twelve invented relatives is written with the real writer of the table and read
back by the real reader. The genome under test is one of them with other bases between the genes.
"""
import copy
import pathlib
import random
import sys
import tempfile
from collections import Counter

HERE = pathlib.Path(__file__).resolve().parents[1]
sys.path[:0] = [str(HERE), str(HERE / "scripts" / "build")]
import build_gene_ends as B                                                    # noqa: E402
from plastanno.annotate import relatives as R, settle_ends as E                # noqa: E402
from plastanno.core import coords, finalize, flags                             # noqa: E402
from plastanno.core.feature import Feature                                     # noqa: E402
from plastanno.output import writers                                           # noqa: E402

n_checks = failed = 0


def check(name, got, want=True):
    global n_checks, failed
    n_checks += 1
    if got != want:
        failed += 1
        print("FAIL %s: got %r, expected %r" % (name, got, want))


rng = random.Random(7)
SENSE = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"
         if a + b + c not in ("TAA", "TAG", "TGA", "ATG", "GTG", "ACG")]
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
dna = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
codons = lambda n: "".join(rng.choice(SENSE) for _ in range(n))

# genes in the direction of transcription: [exon, intron, exon ...]
GENES = {
    "psaA": ["ATG" + codons(20) + "ATG" + codons(60) + "TAA"],                       # a second ATG inside
    "petA": ["ATG" + codons(40) + "TAG"],
    "ndhB": ["ATG" + codons(22) + "ATG" + codons(40) + "TAG"],
    "atpF": ["ATG" + codons(48), "GTGCG" + dna(300) + "CAC", codons(70) + "TAA"],
    "rpl2": ["ATG" + codons(39), "AGTGCG" + dna(200) + "TCA", codons(50) + "TGA"],   # the published intron, one base early
    "psaM": ["ATG" + codons(30) + "TAA"],
    "orf77": ["ATG" + codons(30) + "TAA"],
    "rpoB": ["ACG" + codons(30) + "TAA" + codons(25) + "TGA" + codons(24) + "CAA"],  # edited: two stops inside, one made
}
ORDER = [("psaA", 1), ("petA", -1), ("atpF", 1), ("ndhB", -1), ("rpl2", 1), ("psaM", -1), ("orf77", 1), ("rpoB", -1)]
RRNA = dna(500)


def genome(seed):
    r = random.Random(seed)
    gap = lambda: "".join(r.choice("ACGT") for _ in range(400))
    seq, at = gap(), {}
    for name, d in ORDER:
        x = "".join(GENES[name])
        begin, parts, p = len(seq), [], 0
        for k, piece in enumerate(GENES[name]):
            if k % 2 == 0:
                parts.append((p, p + len(piece)))
            p += len(piece)
        seq += x if d == 1 else rc(x)
        at[name] = [(begin + a, begin + b, 1) if d == 1 else (begin + len(x) - b, begin + len(x) - a, -1) for a, b in parts]
        seq += gap()
    at["rrn5"] = [(len(seq), len(seq) + 500, 1)]
    return seq + RRNA + gap(), at


def table(change=lambda i, at: at, stops=0, number=12):
    """A table of `number` relatives. The bases next to the genes differ from genome to genome, so
    only the inner half of a window is shared, and 24 of 36 bases on average."""
    chosen, row = [], {}
    for i in range(number):
        seq, at = genome(100 + i)
        at = change(i, dict(at))
        chosen.append(("X%d" % i, "Genus%d species" % i, "Genus%d" % i, "Aaceae", "Aales", str(stops)))
        for g, parts in at.items():
            kind = "rRNA" if g.startswith("rrn") else "CDS"
            row.setdefault(kind + "|" + g.lower(), []).append(
                (i, len(parts), sum(e - s for s, e, _ in parts), [R.window(SEQ, *b) if g in SHARED else R.window(seq, *b)
                                                                  for b in R.boundaries(parts if g not in SHARED else change(i, dict(AT))[g])]))
    f = tempfile.NamedTemporaryFile(suffix=".npz", delete=False)
    f.close()
    B.save(f.name, chosen, sorted(row), row, {})
    t = R.Panel(f.name)
    pathlib.Path(f.name).unlink()
    return t


SEQ, AT = genome(1)
SHARED = set(AT)                                  # the relatives' windows are those of the genome itself
KIND = lambda g: "rRNA" if g.startswith("rrn") else "CDS"
ranked = [(i, 1.0) for i in range(12)]


def ask(t, name, parts, edited=False):
    u = R.support((KIND(name), name, parts), SEQ, ranked, t, reach=E.REACH_EDITED if edited else R.REACH)
    return u, E.settle((KIND(name), name, parts), SEQ, u, edited)


T = table()
print("1. the table: written, read, and found again on the genome")
check("genomes", len(T.genomes), 12)
for g, parts in AT.items():
    u = R.support((KIND(g), g, parts), SEQ, ranked, T)
    check("%s: every end is found where it is" % g, [dict(c) for c in u["ends"]], [{0: 12}] * (2 * len(parts)))
    check("%s: nothing is moved" % g, E.settle((KIND(g), g, parts), SEQ, u)[1], [])
check("nearest ranks all relatives", len(R.nearest([(KIND(g), g, p) for g, p in AT.items()], SEQ, T)), 12)
check("whole joins the two pieces, plus", R.whole([(90, 100, 1), (0, 7, 1), (20, 30, 1)], 100), [(90, 107, 1), (20, 30, 1)])
check("whole joins the two pieces, minus", R.whole([(0, 7, -1), (90, 100, -1)], 100), [(90, 107, -1)])
check("whole leaves other exons", R.whole([(80, 99, 1), (0, 7, 1)], 100), [(80, 99, 1), (0, 7, 1)])

print("2. start codons")
s, e, d = AT["psaA"][0]
late = [(s + 63, e, d)]                                             # our call at the inner ATG
u, (new, moves) = ask(T, "psaA", late)
check("moved to the start of the relatives", (new, moves), (AT["psaA"], [(0, -63, 12, 12)]))


def some(k, name, parts):
    return table(lambda i, at: {**at, name: parts} if i < k else at)


check("8 of 12 are not enough", ask(some(4, "psaA", late), "psaA", late)[1][1], [])
check("10 of 12 are", ask(some(2, "psaA", late), "psaA", late)[1][0], AT["psaA"])
few = table(number=4)
check("four relatives are too few", E.settle(("CDS", "psaA", late), SEQ, R.support(
    ("CDS", "psaA", late), SEQ, ranked[:4], few))[1], [])
inside = [(s + 30, e, d)]                                           # no start codon there
check("not to a codon that starts nothing", ask(some(12, "psaA", inside), "psaA", AT["psaA"])[1][1], [])
check("not out of frame", ask(some(12, "psaA", [(s + 1, e, d)]), "psaA", AT["psaA"])[1][1], [])
b = AT["ndhB"][0]
inner = [(b[0], b[1] - 69, -1)]
check("ndhB, whose start is known, stays", ask(T, "ndhB", inner)[1][1], [])
check("the same shift in another gene is made", E.settle(
    ("CDS", "petA", inner), SEQ, R.support(("CDS", "ndhB", inner), SEQ, ranked, T))[0], AT["ndhB"])
check("GTG does not replace ATG", (lambda q: E.settle(("CDS", "psaA", [(0, 99, 1)]), q, {
    "exons": Counter({1: 12}), "ends": [{-9: 12}, {0: 12}], "begins": "ATG", "length": 99, "group II": []})[1])(
    "C" * 300), [])
gtg = "CCC" + "GTGCCACCA" + "ATG" + "CCA" * 30 + "TAA" + "C" * 50
told = lambda o, begins, n=1: {"relatives": 12, "exons": Counter({n: 12}), "ends": [{o: 12}, {0: 12}], "begins": begins, "length": 99, "group II": []}
check("GTG does not replace ATG, in an open frame", E.settle(("CDS", "x", [(12, 108, 1)]), gtg, told(-9, "ATG"))[1], [])
check("GTG replaces a codon that starts nothing", E.settle(("CDS", "x", [(15, 108, 1)]), gtg, told(-12, "CCA"))[0], [(3, 108, 1)])
check("a frame with a stop codon stays closed", E.settle(
    ("CDS", "x", [(12, 108, 1)]), gtg.replace("GTGCCACCA", "ATGTAACCA"), told(-9, "ATG"))[1], [])
check("unless stop codons are edited there", E.settle(
    ("CDS", "x", [(12, 108, 1)]), gtg.replace("GTGCCACCA", "ATGTAACCA"), told(-9, "ATG"), True)[0], [(3, 108, 1)])
check("ndhD keeps its ACG", E.settle(
    ("CDS", "ndhD", [(12, 108, 1)]), gtg.replace("GTGCCACCAATG", "ATGCCACCAACG"), told(-9, "ACG"))[1], [])
check("another gene does not", E.settle(
    ("CDS", "x", [(12, 108, 1)]), gtg.replace("GTGCCACCAATG", "ATGCCACCAACG"), told(-9, "ACG"))[0], [(3, 108, 1)])

print("3. introns")
(a1, b1, _), (a2, b2, _) = AT["atpF"]
off = [(a1, b1 - 3, 1), (a2 - 3, b2, 1)]
check("moved onto the motif", ask(T, "atpF", off)[1][0], AT["atpF"])
(a1, b1, _), (a2, b2, _) = AT["rpl2"]
motif = [(a1, b1 + 1, 1), (a2 + 1, b2, 1)]                          # begins with GTGCG
check("the motif is there", R.group_ii(SEQ, b1 + 1, 1))
check("not moved off the motif", ask(T, "rpl2", motif)[1][1], [])
u = R.support(("CDS", "rpl2", motif), SEQ, ranked, T)
check("and such an intron is MEDIUM", flags.judge("CDS", "rpl2", 2, u)[0], 1)
u["group II"] = [False]
check("but NEEDS_REVIEW without the motif", flags.judge("CDS", "rpl2", 2, u)[0], 0)

print("4. rRNA and tRNA")
s, e, d = AT["rrn5"][0]
check("rRNA end moved", ask(T, "rrn5", [(s + 4, e, d)])[1][0], AT["rrn5"])
check("10 of 12 are not enough for an rRNA", ask(some(2, "rrn5", [(s + 4, e, d)]), "rrn5", [(s + 4, e, d)])[1][1], [])
check("tRNA is never moved", E.settle(("tRNA", "x", [(12, 108, 1)]), gtg, told(-9, "ATG"))[1], [])
check("nor a gene with another number of exons", E.settle(("CDS", "x", [(12, 108, 1)]), gtg.replace("GTG", "ATG"), told(-9, "ATG", 2))[1], [])

print("5. a gene built again, a gene that was missing")
one = [(AT["atpF"][0][0], AT["atpF"][1][1], 1)]
u = R.support(("CDS", "atpF", one), SEQ, ranked, T)
check("two exons instead of one", E.rebuild(("CDS", "atpF", one), SEQ, u, ranked, table=T), (AT["atpF"], 12))
check("a gene like its relatives' is left alone", E.rebuild(
    ("CDS", "atpF", AT["atpF"]), SEQ, R.support(("CDS", "atpF", AT["atpF"]), SEQ, ranked, T), ranked, table=T), None)
rest = [(KIND(g), g, p) for g, p in AT.items() if g not in ("psaM", "orf77", "rpoB")]
check("psaM is found, orf77 is not sought", E.missing(rest, SEQ, ranked, table=T), [("CDS", "psam", AT["psaM"], 12, 12)])
broken = SEQ[:AT["psaM"][0][0] + 30] + rc("TAA") + SEQ[AT["psaM"][0][0] + 33:]
check("not when its frame is broken", E.missing(rest, broken, ranked, table=T), [])
seldom = table(lambda i, at: at if i < 5 else {k: v for k, v in at.items() if k != "psaM"})
check("not when most relatives lack it", E.missing(rest, SEQ, ranked, table=seldom), [])
check("not where another CDS is", E.missing(rest + [("CDS", "petN", AT["psaM"])], SEQ, ranked, table=T), [])
turned = SEQ[AT["psaM"][0][0] + 40:] + SEQ[:AT["psaM"][0][0] + 40]          # psaM lies across position 1
got = E.missing([("CDS", "psaA", [(0, 1, 1)])], turned, ranked, table=T)
check("found across position 1", [x[2] for x in got if x[1] == "psam"], [[(len(SEQ) - 40, len(SEQ) + 56, -1)]])

print("6. the whole step on features")
real, R._panel = R._panel, T
CAT = {"psaM": {}, "PsaM": {}, "psam": {}}


def features(skip=(), **other):
    out = []
    for g, parts in AT.items():
        if g in skip:
            continue
        f = Feature(gene_name=g, gene_type=KIND(g), strand=parts[0][2])
        E.write_parts(f, other.get(g, parts), len(SEQ))
        out.append(f)
    return out


same = features()
before = [f.to_dict() for f in same]
out, told_of, log, near = E.run(same, SEQ, CAT)
check("nothing changes where all agree", ([f.to_dict() for f in out], log), (before, []))
check("every gene was asked about", {id(f) for f in out} == set(told_of))
out, told_of, log, near = E.run(features(skip=("psaM", "rpoB", "orf77"), psaA=late, atpF=one), SEQ, CAT)
by = {f.gene_name: f for f in out}
check("three changes", len(log), 3)
check("psaM has its usual name and place", E.parts_of(by["psaM"], len(SEQ)), AT["psaM"])
check("psaA", (by["psaA"].start, by["psaA"].end), AT["psaA"][0][:2])
check("atpF", by["atpF"].exons, [p[:2] for p in AT["atpF"]])
check("each says so", [sum(x.startswith(E.NOTE) for x in by[g].notes) for g in ("psaA", "atpF", "psaM", "petA")], [1, 1, 1, 0])
for order in ("Selaginellales", "Lycopodiales", "Isoetales"):
    real_genomes, T.genomes = T.genomes, [(*g[:4], order if i == near[0][0] else g[4], g[5]) for i, g in enumerate(T.genomes)]
    left, told_l, log, _ = E.run(features(skip=("psaM", "rpoB", "orf77"), psaA=late, atpF=one), SEQ, CAT)
    check("%s: nothing moved, built or added" % order, (log, [f.gene_name for f in left if f.gene_name in ("psaM", "rpoB")],
          E.parts_of(next(f for f in left if f.gene_name == "psaA"), len(SEQ))), ([], [], late))
    check("%s: every gene was asked about for its flag" % order, {id(f) for f in left} == set(told_l))
    T.genomes = [(*g[:4], order if i != near[0][0] else g[4], g[5]) for i, g in enumerate(real_genomes)]
    check("%s: only the nearest plastome decides" % order, E.too_few(near, T), False)
    T.genomes = real_genomes
moved3 = features(psaA=late)
moved3[0].notes = [finalize.MOVED_5P + "x", finalize.COMPLETED_3P + "y"]
E.run(moved3, SEQ, CAT)
check("a note on the old start goes, one on the end stays",
      [x[:8] for x in moved3[0].notes], [finalize.COMPLETED_3P[:8], E.NOTE[:8]])
R._panel = real
n = 1000
for parts, strand in (([(990, 1010, 1)], 1), ([(990, 1010, -1)], -1), ([(950, 980, 1), (990, 1010, 1)], 1),
                      ([(1030, 1050, -1), (980, 1010, -1)], -1), ([(100, 200, -1), (20, 50, -1)], -1)):
    f = Feature(gene_name="x", gene_type="CDS", strand=strand)
    E.write_parts(f, parts, n)
    want = [(s % n, e - (s // n) * n, d) for s, e, d in parts]
    check("written and read again %s" % parts, E.parts_of(f, n), want)
    check("start and end %s" % parts, (f.start, f.end), (min(p[0] for p in parts) % n, (max(p[1] for p in parts) - 1) % n + 1))

f = Feature(gene_name="rps12", gene_type="CDS", strand=1, start=100, end=200, exons=[(1, 2), (3, 4)], exon_strands=[1, -1])
E.write_parts(f, [(100, 200, 1), (990, 1010, -1)], n)
check("a trans-spliced gene keeps the order of its exons", (f.exons, f.exon_strands), ([(100, 200), (0, 10), (990, 1000)], [1, -1, -1]))
check("a window found twice is not found", R.scan(R.as_array("CCACGTCCACGTCC"), R.as_array("ACGT")), (0, -1))
check("found once", R.scan(R.as_array("CCACGTCCAGGTCC"), R.as_array("ACGT")), (4, 2))

print("7. RNA editing of stop codons")
E_T = table(stops=20)
check("read from the relatives", (R.edits_stops(ranked, E_T), R.edits_stops(ranked, T)), (True, False))
half = table(stops=2)
check("two such CDS are not enough", R.edits_stops(ranked, half), False)
g = AT["rpoB"][0]
cut = [(g[0], g[1] - 96, -1)]
u, (new, moves) = ask(E_T, "rpoB", cut, True)
check("the start before the stop codon is taken", new, AT["rpoB"])
check("not in other plants", ask(T, "rpoB", cut)[1][1], [])
check("too many stop codons are not read through", E.sound([(0, 300, 1)], "ATG" + "TAA" * 5 + "CCA" * 93 + "TAA", True), 5)
R._panel = E_T
fs = features()
fs, told_of, log, near = E.run(fs, SEQ, CAT)
R._panel = real
rpob = next(f for f in fs if f.gene_name == "rpoB")
check("marked, and only the gene is that needs it", [f.gene_name for f in fs if f.edits_stops and f.gene_name == "rpoB"], ["rpoB"])
finalize.finalize_qc(fs, SEQ)
check("the edited codons", rpob.edited_codons, [(31, "TAA", "Q"), (57, "TGA", "R"), (82, "CAA", "TERM")])
check("the protein", (rpob.protein[0], rpob.protein[31], rpob.protein[57], len(rpob.protein), "*" in rpob.protein), ("M", "Q", "R", 82, False))
check("the start", rpob.rna_edited_start)
check("the validator has nothing against it", [f.gene_name for f, _ in finalize.submission_check(fs, SEQ)], [])
plain = copy.deepcopy(rpob)
plain.edits_stops = plain.acg_agreed = False
finalize.finalize_qc([plain], SEQ)
check("without the relatives it is broken", len(finalize.submission_check([plain], SEQ)), 1)
with tempfile.TemporaryDirectory() as tmp:
    p = pathlib.Path(tmp)
    writers.write_tbl(fs, "T", p / "t.tbl", genome_len=len(SEQ))
    lines = [x.strip() for x in open(p / "t.tbl") if "transl_except" in x]
    top = g[1]
    check("feature table", lines, ["transl_except\t(pos:complement(%d..%d),aa:%s)" % (top - 3 * k - 2, top - 3 * k, aa)
                                   for k, aa in ((0, "Met"), (31, "Gln"), (57, "Arg"), (82, "TERM"))])
    writers.write_genbank(fs, SEQ, "T", len(SEQ), {}, [], p / "t.gb")
    from Bio import SeqIO
    q = {f.qualifiers["gene"][0]: f.qualifiers for f in SeqIO.read(p / "t.gb", "genbank").features if f.type == "CDS"}
    check("GenBank file", [k for k, v in q.items() if "exception" in v], ["rpoB"])
    rpob.rna_edited_start = False
    writers.write_genbank(fs, SEQ, "T", len(SEQ), {}, [], p / "t.gb")
    check("also when only stop codons are edited", (p / "t.gb").read_text().count("/exception="), 1)
place = writers._codon_place
check("codon on the plus strand", place([((10, 19), 1)], 1), "14..16")
check("on the minus strand", place([((10, 19), -1)], 0), "complement(17..19)")
check("across an intron", place([((10, 14), 1), ((20, 25), 1)], 1), "join(14..14,21..22)")
check("across an intron, minus", place([((20, 24), -1), ((10, 15), -1)], 1), "complement(join(14..15,21..21))")

print("8. flags")
votes = lambda *v: {"relatives": 20, "exons": Counter({1: 20}), "ends": [Counter(x) for x in v], "begins": "ATG", "length": 99, "group II": []}
J = lambda *v, kind="CDS", name="x": flags.judge(kind, name, 1, votes(*v))[0]
check("18 of 20", J({0: 18, 9: 2}, {0: 20}), 2)
check("17 of 20", J({0: 17, 9: 3}, {0: 20}), 1)
check("9 of 20", J({0: 9, 9: 11}, {0: 20}), 0)
check("a stop codon elsewhere", J({0: 20}, {9: 20}), 1)
check("few placed", J({0: 4, None: 16}, {0: 20}), 1)
check("the start of ndhB", J({9: 20}, {0: 20}, name="ndhB"), 1)
check("an RNA two bases off", J({2: 20}, {0: 20}, kind="tRNA"), 1)
check("an RNA nine bases off", J({9: 20}, {0: 20}, kind="rRNA"), 0)
check("another number of exons", flags.judge("CDS", "x", 2, votes({0: 20}, {0: 20}))[0], 0)
check("no relatives", flags.judge("CDS", "x", 1, None)[0], 1)
fs = [Feature(gene_name=x, gene_type="CDS", start=0, end=9, flag="MEDIUM") for x in "abcdef"]
fs[2].notes = [finalize.SUBMIT + "would fail NCBI validation: no stop codon at the 3' end (AAA); flag lowered from HIGH"]
fs[3].notes = [finalize.SUBMIT + "its start codon was moved by the pipeline (z): check its start; flag lowered from HIGH"]
fs[4].is_pseudogene = True
good, bad = votes({0: 20}, {0: 20}), votes({0: 5, 9: 15}, {0: 20})
flags.set_flags(fs, dict(zip(map(id, fs), (good, bad, good, good, good, votes({0: 14, 9: 6}, {0: 20})))), lambda a: 1)
check("flags", [f.flag for f in fs], ["HIGH", "NEEDS_REVIEW", "NEEDS_REVIEW", "HIGH", "MEDIUM", "MEDIUM"])
check("confidence", [round(f.confidence, 2) for f in fs if not f.is_pseudogene], [1.0, 0.25, 0.49, 1.0, 0.7])
check("the reason is given", fs[1].notes, [flags.NOTE + "start: here in 5 of 20 related plastomes, 9 bp downstream in 15"])
check("a repaired start that the relatives share needs no look", fs[3].notes, [])
check("no word of a flag that is no longer used", fs[2].notes[0].endswith("(AAA)"))
flags.set_flags(fs, dict(zip(map(id, fs), (good,) * 6)), lambda a: 1)
check("set again, the old reason is gone", fs[1].notes, [])

print("9. the table that is shipped")
P = R.panel()
check("more than 4,000 plastomes", len(P.genomes) > 4000)
check("it is in the package", '"data/*.npz"' in open(HERE / "pyproject.toml").read())
check("every name Plastanno writes leads to a gene", [x for x in ("CDS|psbN", "CDS|ycf3", "CDS|clpP", "rRNA|rrn4.5", "tRNA|trnfM-CAU", "tRNA|trnH-GUG")
                                                      if P.row_name(*x.split("|")) not in P.genes], [])

print("%d checks, %d failed" % (n_checks, failed))
sys.exit(1 if failed else 0)
