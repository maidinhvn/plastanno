#!/usr/bin/env python3
"""The faults found by the full review for 3.2.1, one section each.

Every section holds the case that went wrong, the same case on the other strand where the
strand matters, and the neighbouring cases that must stay as they are.
"""
import os, random, sys, tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from plastanno import pipeline as P                            # noqa: E402
from plastanno.annotate import special_cases as S              # noqa: E402
from plastanno.core.feature import Feature                     # noqa: E402
from plastanno.identify import engine_a as A                   # noqa: E402
from plastanno.identify import intron_refine as I              # noqa: E402
from plastanno.output import writers as W                      # noqa: E402

RUN, FAIL = [0], []


def check(label, got, want=True):
    RUN[0] += 1
    ok = got == want
    print("  %-78s %s" % (label, "ok" if ok else "FAIL got=%r want=%r" % (got, want)))
    if not ok:
        FAIL.append(label)


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


rng = random.Random(321)
rnd = lambda k: "".join(rng.choice("ACGT") for _ in range(k))
tmp = tempfile.mkdtemp()

# ── 1. intron-bearing tRNA ────────────────────────────────────────────────────
print("1. intron-bearing tRNA")
K1, K2 = "GGGTTGCTAACTCAACGGTAGAGTACTCGGCTTTTAA", "CCGACTAGTTCCGGGTTCGAGTCCCGGGCAACCCA"
G1, G2 = "GCGGGTATAGTTTAGTGGTAAAA", "CCCTAGCCTTCCAAGCTAACGATGCGGGTTCGATTCCCGCTACCCGCT"
A1, A2 = "GGGGATATAGCTCAGTTGGTAGAGCTCCGCTCTTGCAA", "GGCGGATGTCAGCGGTTCGAGTCCGCTTATCTCCA"


def database(name, sets):
    """An exon database: {gene: [(exon 1, exon 2, how many records)]}."""
    path = os.path.join(tmp, name + ".fasta")
    with open(path, "w") as fh:
        for gene, rows in sets.items():
            i = 0
            for a, b, n in rows:
                for _ in range(n):
                    i += 1
                    fh.write(">NC_%06d_%s_e1\n%s\n>NC_%06d_%s_e2\n%s\n" % (i, gene, a, i, gene, b))
    return path


db = database("all", {"trnK-UUU": [(K1, K2, 30)], "trnG-UCC": [(G1, G2, 30)],
                      "trnG-GCC": [(G1, G2, 30)], "trnA-UGC": [(A1, A2, 30)]})


def locus(e1, e2, intron_len, before=4000, after=9000):
    it = "GTGCG" + rnd(intron_len - 9) + "CTAC"
    g = rnd(before) + e1 + it + e2 + rnd(after)
    m = before + len(e1) + intron_len
    return g, [(before, before + len(e1)), (m, m + len(e2))]


def trna(name, exons, strand):
    return Feature(gene_name=name, gene_type="tRNA", start=exons[0][0], end=exons[-1][1],
                   strand=strand, engine="B", exons=list(exons), has_intron=len(exons) > 1)


def find(g, have=()):
    return [(f.gene_name, f.exons, f.strand, f.start, f.end)
            for f in I.find_lost_pairs(list(have), g, db, len(g))]


flip = lambda ex, L: [(L - b, L - a) for a, b in reversed(ex)]
for n in (2500, 5300):
    g, ex = locus(K1, K2, n)
    L = len(g)
    check("trnK-UUU with an intron of %d bp is found" % n, find(g),
          [("trnK-UUU", ex, 1, ex[0][0], ex[1][1])])
    back = flip(ex, L)
    check("  and on the other strand", find(rc(g)), [("trnK-UUU", back, -1, back[0][0], back[1][1])])
g, ex = locus(K1, K2, 6500)
check("an intron of 6.5 kb is too long for trnK-UUU", find(g), [])
g, ex = locus(G1, G2, 700)
check("trnG-UCC is found, and trnG-GCC is not added beside it", [x[0] for x in find(g)], ["trnG-UCC"])
g2, _ = locus(G1, G2, 2600)
check("2.6 kb is too long for trnG-UCC", find(g2), [])
check("a gene that is already there is not searched for",
      find(g, [trna("trnG-UCC", ex, 1)]), [])
check("  not even when the call lies somewhere else", find(g, [trna("trnG-UCC", [(9000, 9023), (9700, 9748)], 1)]), [])
check("nor is a place that another tRNA of that strand holds",
      find(g, [trna("trnS-GCU", [ex[1]], 1)]), [])
check("a tRNA on the opposite strand does not stand in the way",
      len(find(g, [trna("trnS-GCU", [ex[1]], -1)])), 1)
one, ex = locus(A1, A2, 800, 3000, 3000)
g = one + rnd(4000) + rc(one)
check("both copies of trnA-UGC, one in each repeat", [(x[0], x[2]) for x in find(g)],
      [("trnA-UGC", 1), ("trnA-UGC", -1)])
check("two copies on the same strand are not an IR pair", len(find(one + rnd(4000) + one)), 1)
kk, _ = locus(K1, K2, 2500, 3000, 3000)
check("but only one trnK-UUU, though its sequence is there twice", len(find(kk + rnd(4000) + rc(kk))), 1)
check("no exons, nothing found", find(rnd(12000)), [])
m = list(K2); m[5], m[11], m[17], m[23], m[29], m[33] = "TTACAT"
check("exons that fit badly are not taken", find(locus(K1[:20] + rnd(17), "".join(m), 2500)[0]), [])

g, ex = locus(G1, G2, 700)
L = len(g)
far = [(12000, 12038), (12800, 12836)]


def drop(g, f):
    kept, gone = I.drop_false_pairs([f], g, db, len(g))
    return "kept" if kept == [f] and not gone else "dropped" if gone == [f] and not kept else "?"


check("a true pair is kept", drop(g, trna("trnG-UCC", ex, 1)), "kept")
check("a true pair under a misread name is kept", drop(g, trna("trnS-UCC", ex, 1)), "kept")
check("a true pair called on the wrong strand is kept", drop(g, trna("trnG-UCC", ex, -1)), "kept")
check("trnS-UGA with an intron is dropped", drop(g, trna("trnS-UGA", far, 1)), "dropped")
check("trnG-UCC where no exon of it lies is dropped", drop(g, trna("trnG-UCC", far, 1)), "dropped")


def worn(x, every):
    return "".join("CGTA"["ACGT".index(c)] if i % every == every - 1 else c for i, c in enumerate(x))


for every, want in ((7, "kept"), (3, "dropped")):
    h, hx = locus(worn(G1, every), worn(G2, every), 700)
    fit = max(p[0] for p in I._placements(h[hx[0][0] - 200:hx[1][1] + 200], I.load_donors(db)["trnG-UCC"]))
    check("exons that differ at one base in %d fit at %.1f: %s" % (every, fit, want),
          (drop(h, trna("trnG-UCC", hx, 1)), 0.6 < fit < 1.8), (want, True))
check("a tRNA of one piece is never dropped", drop(g, trna("trnS-UGA", [far[0]], 1)), "kept")
split = [(0, 24), (L - 48, L)]
w = trna("trnS-UGA", split, 1)
w.start, w.end = L - 48, 24
check("one piece across position 1 is not a pair", drop(g, w), "kept")
w = trna("trnS-UGA", [(30, 66), (L - 40, L)], 1)
w.start, w.end = L - 40, 66
check("a false pair across position 1 is dropped", drop(g, w), "dropped")
check("without an exon database every call is kept",
      I.drop_false_pairs([trna("trnS-UGA", far, 1)], g, os.path.join(tmp, "none"), L)[1], [])

# three records of 40 hold the reverse complement, and they fit better than the 37 right ones
near = list(G2); near[20] = "C" if G2[20] != "C" else "A"
mixed = database("mixed", {"trnG-UCC": [(G1, "".join(near), 37), (rc(G2), rc(G1), 3)]})
donors = I.load_donors(mixed)["trnG-UCC"]
for _ in range(200):                          # flanks in which both strands give a pair
    g, ex = locus(G1, G2, 700)
    L = len(g)
    near_by = g[ex[1][0] - 1300:ex[1][1] + 1300]
    right, wrong = (I._fitting_pair(x, donors, 1300) for x in (near_by, rc(near_by)))
    if right and wrong:
        break
check("the case itself: the wrong strand has 3 records and the better mean fit",
      (right[0], wrong[0], wrong[1] > right[1]), (37, 3, True))
f = trna("trnG-UCC", [ex[1]], -1)
I.recover_exon_pair([f], g, mixed, L)
check("the strand is the one most records fit, not the best mean fit", (f.strand, f.exons), (1, ex))
f = trna("trnG-UCC", [flip(ex, L)[0]], 1)
I.recover_exon_pair([f], rc(g), mixed, L)
check("  and on the other strand", (f.strand, f.exons), (-1, flip(ex, L)))

# ── 2. ndhB and broken genes ──────────────────────────────────────────────────
print("2. ndhB with an early stop; broken copies and infA")
BODY = "GCA" * 60


def ndhb(third, strand=1, gene="ndhB", gap=15):
    e1 = "ATGATC" + third + "CATGTT" + "GCA" * gap + "ATG" + BODY
    it = "GTGCG" + rnd(400) + "CTAC"
    e2 = BODY + "TAA"
    s = 1500
    g = rnd(s) + e1 + it + e2 + rnd(1500)
    a = [(s, s + len(e1)), (s + len(e1) + len(it), s + len(e1) + len(it) + len(e2))]
    if strand == -1:
        g, a = rc(g), flip(a, len(g))
    f = Feature(gene_name=gene, gene_type="CDS", start=a[0][0], end=a[1][1], strand=strand,
                engine="A", exons=list(a))
    return g, f, a


new = 5 + 15
for st in (1, -1):
    g, f, a = ndhb("TGA", st)
    d = S.settle_start(f, g)
    want = [(a[0][0] + 3 * new, a[0][1]), a[1]] if st == 1 else [a[0], (a[1][0], a[1][1] - 3 * new)]
    check("ndhB starts after the stop in its third codon (%s)" % "-+"[st > 0], (d, f.exons), (new, want))
g, f, a = ndhb("TGG")
check("ndhB without that stop keeps its start", (S.settle_start(f, g), f.exons), (0, a))
g, f, a = ndhb("TGA", gene="ndhA")
check("another gene with such a stop is left alone", (S.settle_start(f, g), f.exons), (0, a))
g, f, a = ndhb("TGA", gap=50)
check("no start codon near by: nothing moves", (S.settle_start(f, g), f.exons), (0, a))


def marks(rows):
    """rows of (gene, coding sequence, strand); returns {index: reason} for the pseudogenes."""
    g, feats = rnd(200), []
    for gene, seq, st in rows:
        s = len(g)
        g += (seq if st == 1 else rc(seq)) + rnd(200)
        feats.append(Feature(gene_name=gene, gene_type="CDS", start=s, end=s + len(seq),
                             strand=st, engine="B", exons=[(s, s + len(seq))]))
        feats[-1].flag = "NEEDS_REVIEW"
    out = S.mark_pseudogenes(feats, g)
    assert len(out) == sum(f.is_pseudogene for f in feats)
    return [i for i, f in enumerate(feats) if f.is_pseudogene and f.pseudogene_reason and f.flag == "MEDIUM"]


good, stop, cut, nostart = ("ATG" + BODY + "TAA", "ATG" + "GCA" * 9 + "TAG" + "GCA" * 30 + "TAA",
                            "ATG" + "GCA" * 30 + "GC" + "TAA", "GCA" * 40 + "TAA")
check("infA: a stop inside, a broken frame, no start codon",
      marks([("infA", stop, 1), ("infA", cut, -1), ("infA", nostart, 1)]), [0, 1, 2])
check("infA: an open frame stays a gene", marks([("infA", good, 1), ("infA", "ATT" + good[3:], 1)]), [])
check("infA with one base over", marks([("infA", good + "G", 1)]), [0])
check("infA without a stop codon at the end", marks([("infA", good[:-3], 1)]), [0])
check("a broken copy beside an intact one", marks([("rpl22", good, 1), ("rpl22", nostart, -1)]), [1])
check("the only copy of a gene is never marked", marks([("rpl22", nostart, 1)]), [])
check("nor are two broken copies", marks([("rpl22", nostart, 1), ("rpl22", "GCA" * 80 + "TAA", 1)]), [])
check("an intact copy of another gene does not count", marks([("rps19", good, 1), ("rpl22", nostart, 1)]), [])
check("a broken copy of full length is left for review",
      marks([("rpl22", good, 1), ("rpl22", "GCA" + good[3:], 1)]), [])
check("ACG edited to AUG is a start", marks([("ndhD", good + "", 1), ("ndhD", "ACG" + "GCA" * 9 + "TAA", 1)]), [])
check("rps12 and ycf1 have rules of their own",
      marks([(x, y, 1) for x in ("rps12", "ycf1") for y in (good, nostart)]), [])
broken = [("infA", stop, 1), ("rpl22", good, 1), ("rpl22", nostart, -1)]
check("outside the flowering plants (chlB, chlL, chlN) RNA editing may mend the frame: nothing is marked",
      [marks(broken + [(g, good, 1) for g in c]) for c in (("chlB", "chlL", "chlN"), ("chlL", "chlN"))], [[], []])
check("one stray chlB call does not make a genome a fern", marks(broken + [("chlB", good, 1)]), [0, 2])

# ── 3. rRNA copies ────────────────────────────────────────────────────────────
print("3. rRNA copies")


def rr(gene, s, e, st=1):
    return Feature(gene_name=gene, gene_type="rRNA", start=s, end=e, strand=st, engine="A", s_ref=0.9)


L = 150000
get = lambda fs: [(f.gene_name, f.start, f.end, f.exons) for f in A.settle_rrna_copies(fs, L)]
two = [rr("rrn16", 100000, 101491), rr("rrn16", 140000, 141491, -1)]
check("two complete copies stay", len(get(two)), 2)
check("a fragment beside them goes", get(two + [rr("rrn16", 30000, 30182)]), get(two))
check("a copy of one fifth stays", len(get(two + [rr("rrn16", 30000, 30299)])), 3)
check("the only copy stays, however short", len(get([rr("rrn4.5", 5000, 5053)])), 1)
check("fragments are measured against their own gene",
      len(get([rr("rrn23", 1000, 3810), rr("rrn5", 5000, 5121)])), 2)
check("a gene cut by position 1 is one gene", get([rr("rrn16", 0, 839), rr("rrn16", L - 652, L)]),
      [("rrn16", L - 652, 839, [(0, 839), (L - 652, L)])])
check("  also when BLAST stopped a few bases short", get([rr("rrn16", 3, 839), rr("rrn16", L - 652, L - 5)]),
      [("rrn16", L - 652, 839, [(0, 839), (L - 652, L)])])
check("pieces on different strands are not joined", len(get([rr("rrn16", 0, 839), rr("rrn16", L - 652, L, -1)])), 2)
check("nor is one that ends well before position 1", len(get([rr("rrn16", 0, 839), rr("rrn16", L - 900, L - 40)])), 2)
check("both pieces small beside a complete copy: joined first, then kept",
      len(get([rr("rrn16", 0, 200), rr("rrn16", L - 250, L), rr("rrn16", 50000, 51491)])), 2)

# ── 4. input and report ───────────────────────────────────────────────────────
print("4. input and report")


def fasta(name, text):
    path = os.path.join(tmp, name)
    with open(path, "w") as fh:
        fh.write(text)
    return path


def error(text):
    try:
        P.read_genome(fasta("x.fa", text))
    except P.InputError as e:
        return str(e)
    return None


check("one sequence is read", str(P.read_genome(fasta("a.fa", ">a b\nACGT\nac\n")).seq), "ACGTac")
check("two sequences are refused with their number", "holds 2 sequences" in (error(">a\nAC\n>b\nGT\n") or ""))
check("an empty file is refused", "no sequence" in (error("") or ""))
check("so is a header without a sequence", "no sequence" in (error(">a\n") or ""))
from pathlib import Path                                       # noqa: E402
from plastanno import cli                                      # noqa: E402
many = os.path.join(tmp, "many")
os.makedirs(many)
for x in ("b.fasta", "a.fa", "a.FNA", "c.fas", "notes.txt", "d.gb"):
    open(os.path.join(many, x), "w").write(">x\nA\n")
files = cli.genome_files(many)
check("batch takes the four FASTA endings and nothing else", [f.name for f in files], ["a.FNA", "a.fa", "b.fasta", "c.fas"])
check("  and never writes two genomes into one folder",
      [cli.folder_name(f, files) for f in files], ["a.FNA", "a.fa", "b", "c"])
src = open(P.__file__).read()
from Bio.SeqRecord import SeqRecord                            # noqa: E402
from Bio.Seq import Seq as BioSeq                              # noqa: E402
asked, keep_run = [], A.run_exonerate_region
A.run_exonerate_region = lambda **k: asked.append(k["prot_acc"]) or []
ref = {"psbN": [SeqRecord(BioSeq("METATLV"), id="mine")], "psbA": [SeqRecord(BioSeq("MTAI"), id="other")]}
A.run_exonerate_gene(rnd(500), "pbf1", tmp, {}, {}, ref_proteins=ref)
check("--reference: psbN of the user is used for the gene the database calls pbf1", set(asked), {"mine"})
A.run_exonerate_region = keep_run
check("--reference: a file without a CDS is refused", "no CDS could be read from it" in src)
check("the pipeline reads the sequence in upper case", "genome_seq = str(record.seq).upper()" in src)

feats = [Feature(gene_name=n, gene_type=t, start=s, end=s + 90, strand=1, engine="B", confidence=0.9)
         for n, t, s in (("psbA", "CDS", 100), ("ycf1", "CDS", 400), ("ycf1", "CDS", 800),
                         ("trnH-GUG", "tRNA", 10), ("rrn16", "rRNA", 1200))]
feats[2].is_pseudogene = True
rep = os.path.join(tmp, "r.report")
W.write_report(feats, "x", 2000, {"LSC": (0, 600), "IRb": (600, 900), "IRa": (1900, 200)}, [], 12.34, rep)
text = open(rep).read()
line = lambda key: next((x.split(":", 1)[1].strip() for x in text.split("\n") if x.strip().startswith(key)), None)
check("a pseudogene is not counted as a CDS", (line("CDS  "), line("Pseudogene:"), line("Total  ")), ("2", "1", "5"))
check("the categories add up to the same total", [x.split()[-1] for x in text.split("\n") if "Total genes" in x], ["5"])
check("regions are written 1-based", (line("LSC:"), line("IRb:")), ("1 - 600 (600 bp)", "601 - 900 (300 bp)"))
check("a region across position 1 has its true length", line("IRa:"), "1,901 - 200 (300 bp)")
check("the run time is written", line("Runtime"), "12.3s")
check("  and the pipeline passes it", "elapsed      = time.time() - t_start" in src)
check("the provenance file has the name of the other files", "_write_provenance(out_dir, _sanitize_id(prefix)" in src)

# ── 5. programs that fail ─────────────────────────────────────────────────────
print("5. programs that fail")
import subprocess                                              # noqa: E402
from plastanno.identify import engine_b as B, external as X    # noqa: E402
from plastanno.identify import ir_detector as D, trna_hybrid as H  # noqa: E402


def program(name, script):
    path = os.path.join(tmp, "bin_" + str(len(os.listdir(tmp))))
    os.makedirs(path)
    with open(os.path.join(path, name), "w") as fh:
        fh.write("#!/bin/sh\n" + script + "\n")
    os.chmod(os.path.join(path, name), 0o755)
    return path


def message(fn, *a, **k):
    try:
        fn(*a, **k)
    except X.ToolError as e:
        return str(e)
    except Exception as e:                                     # noqa: BLE001
        return "%s: %s" % (type(e).__name__, e)
    return None


old_path = os.environ["PATH"]


def with_failing(name, fn, *a, **k):
    os.environ["PATH"] = program(name, "echo planted >&2; exit 3") + os.pathsep + old_path
    try:
        return message(fn, *a, **k)
    finally:
        os.environ["PATH"] = old_path


want = lambda name: "%s failed (exit status 3): planted" % name
g = rnd(3000)
check("a program that works returns its output", X.run_tool(["echo", "x"]).stdout, "x\n")
check("one that is not installed is named", "no_such_program was not found" in (message(X.run_tool, ["no_such_program"]) or ""))
hmm = os.path.join(tmp, "hmm")
os.makedirs(hmm)
open(os.path.join(tmp, "all_profiles.hmm"), "w").write("HMMER3/f\n")
orf = "ATG" + "GCA" * 300 + "TAA"
check("hmmsearch", with_failing("hmmsearch", B.run_hmm_scan, rnd(300) + orf + rnd(300), hmm), want("hmmsearch"))
check("ARAGORN", with_failing("aragorn", B.run_aragorn, g, len(g)), want("aragorn"))
db_file = os.path.join(tmp, "db")
open(db_file + ".nhr", "w").write("")
check("blastn, tRNA", with_failing("blastn", B.blast_trna, g, db_file), want("blastn"))
check("blastn, tRNA exons", with_failing("blastn", B.blast_intron_trna, g, db_file), want("blastn"))
check("blastn, rRNA", with_failing("blastn", A.detect_rrna, g, {"rrn16": db_file}), want("blastn"))
check("blastn, inverted repeat", with_failing("blastn", D.detect_ir_boundaries, g), want("blastn"))
saved, A.EXONERATE = A.EXONERATE, os.path.join(program("exonerate", "echo planted >&2; exit 3"), "exonerate")
check("Exonerate", message(A.run_exonerate_region, g, "MAAA" * 20, "psbA", "p", 0, 2000), want("exonerate"))
A.EXONERATE = saved
real = subprocess.run


def slow(cmd, *a, **k):
    raise subprocess.TimeoutExpired(cmd, k.get("timeout"))


subprocess.run = slow
check("hmmsearch that does not finish", "did not finish" in (message(B.run_hmm_scan, rnd(300) + orf + rnd(300), hmm) or ""))
check("Exonerate that does not finish", "did not finish psbA" in (message(A.run_exonerate_region, g, "MAAA" * 20, "psbA", "p", 0, 2000) or ""))
subprocess.run = real
check("the command line shows the message, not a traceback",
      issubclass(H.TrnascanUnavailable, X.ToolError)
      and "except (InputError, OutputError, ToolError)" in open(P.__file__.replace("pipeline.py", "cli.py")).read())

print("%d checks, %d failed" % (RUN[0], len(FAIL)))
sys.exit(1 if FAIL else 0)
