"""What goes to GenBank (.tbl and .fsa): one name in both files, no internal remark, no invented locus_tag, the gene name where table2asn finds the right copy."""
import argparse, contextlib, io, os, re, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from pathlib import Path                                                       # noqa: E402
from plastanno.core.feature import Feature                                     # noqa: E402
from plastanno.output import verify                                            # noqa: E402
from plastanno.output.writers import write_all, write_fsa, write_tbl           # noqa: E402
from plastanno import cli                                                      # noqa: E402
n = bad = 0
def check(name, got, want=True):
    global n, bad
    n += 1; bad += got != want
    print("  %s %s%s" % ("ok  " if got == want else "FAIL", name, "" if got == want else "  got %r, wanted %r" % (got, want)))

rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
ORF = "ATG" + "GCTAAA" * 20 + "TAA"
G = "C" * 100 + ORF + "C" * 100 + ORF + "C" * 100 + rc(ORF) + "C" * 100 + "GCATGC" * 12 + "C" * 128
at = [100, 100 + len(ORF) + 100, 300 + 2 * len(ORF)]
def cds(gene, s, strand=1, flag="HIGH"):
    f = Feature(gene_name=gene, gene_type="CDS", start=s, end=s + len(ORF), strand=strand, engine="A", exons=[(s, s + len(ORF))], flag=flag, product=gene + " protein"); f.protein = "M"; return f
def features():
    t = Feature(gene_name="trnH-GUG", gene_type="tRNA", start=at[2] + len(ORF) + 100, end=at[2] + len(ORF) + 172, strand=-1, engine="B", flag="NEEDS_REVIEW", product="tRNA-His")
    p = cds("ycf1", at[1]); p.is_pseudogene = True
    return [cds("rps7", at[0], flag="NEEDS_REVIEW"), p, cds("rps7", at[2], -1), t]
def blocks(path):
    """[(feature key, {qualifier: value})] of a .tbl"""
    out = []
    for l in open(path).read().split("\n")[1:]:
        c = l.split("\t")
        if len(c) > 2 and c[2]: out.append((c[2], {}))
        elif len(c) > 3: out[-1][1][c[3]] = c[4] if len(c) > 4 else ""
    return out
def outputs(accession, prefix, **k):
    d = tempfile.mkdtemp(); o = io.StringIO()
    with contextlib.redirect_stdout(o):
        files = write_all(features(), G, accession, len(G), {"LSC": (0, len(G))}, [], d, prefix, no_plot=True, **k)
    return Path(d), [f.name for f in files], o.getvalue()

print("1. The two files carry one name, whatever the user's FASTA file says")
for acc, prefix, name in (("contig_1", "Daucus_carota", "Daucus_carota"), ("CA1_plastid,", "CA1_plastid, complete genome", "CA1_plastid"), ("NC_1.1", "NC_1.1", "NC_1.1")):
    d, files, said = outputs(acc, prefix, organism="Centella asiatica")
    fsa, tbl = d / (name + ".fsa"), d / (name + ".tbl")
    check("%s: .fsa and .tbl are written" % name, {fsa.name, tbl.name} <= set(files))
    check("%s: same name" % name, (open(fsa).readline().split()[0], open(tbl).readline().split()), (">" + name, [">Feature", name]))
    check("%s: the sequence is the whole genome" % name, "".join(open(fsa).read().split("\n")[1:]), G)
    check("%s: a differing name is announced, with the file to use" % name, (name + ".fsa") in said, acc != name)
    with contextlib.redirect_stdout(io.StringIO()): got = verify.verify_outputs(d, name)
    check("%s: the output check reads it" % name, got[".fsa"], "%d bp" % len(G))
d, _, _ = outputs("a", "a", organism="Daucus carota subsp. sativus")
check("header: taxon, chloroplast, circle, code 11", open(d / "a.fsa").readline().strip(),
      ">a [organism=Daucus carota subsp. sativus] [location=chloroplast] [topology=circular] [completeness=complete] [gcode=11]")
for org in (None, "", "  ", "Viridiplantae"):
    write_fsa(G, "a", d / "x", organism=org); check("no taxon is invented (%r)" % org, "organism" in open(d / "x").readline(), False)
write_fsa(G, "a", d / "x", organism="Aus bus] [gcode=1\n>b"); h = open(d / "x").read()
check("brackets and line breaks in the taxon cannot break the header", (h.split("\n")[1], h.split("\n")[0].count("["), "[gcode=11]" in h.split("\n")[0]), (G[:70], 5, True))

print("2. The output check refuses a pair that table2asn would not match")
def refused(text):
    d, _, _ = outputs("a", "a"); open(d / "a.fsa", "w").write(text)
    try:
        verify.verify_outputs(d, "a", verbose=False); return False
    except verify.OutputError: return True
check("the right one passes", refused(">a [gcode=11]\n" + G + "\n"), False)
for why, text in (("another name", ">b\n" + G), ("a comma after the name", ">a,\n" + G), ("no name", ">\n" + G), ("two sequences", ">a\nACGT\n>b\nACGT\n"), ("no sequence", ">a\n"), ("empty", ""), ("no header", G)):
    check(why + " is refused", refused(text))
d, _, _ = outputs("a", "a"); os.remove(d / "a.fsa")
try: verify.verify_outputs(d, "a", verbose=False); got = "passed"
except verify.OutputError as e: got = "a.fsa" in str(e)
check("a missing .fsa is named", got)

print("3. The table holds only what may be public")
d, _, _ = outputs("a", "a"); b = blocks(d / "a.tbl"); text = open(d / "a.tbl").read()
check("features", [k for k, _ in b], ["gene", "CDS", "gene", "gene", "CDS", "gene", "tRNA"])
check("no remark on confidence", [w for w in ("note", "confidence", "review", "HIGH") if w in text], [])
check("... it is in the report", all(re.search(r"^  %s +engine" % g, open(d / "a.report").read(), re.M) for g in ("rps7", "trnH-GUG")))
check("... and in the .gb", open(d / "a.gb").read().count("NEEDS_REVIEW") >= 2)
check("no locus_tag unless asked for", "locus_tag" in text or "PLAS" in text, False)
check("the gene name stands on every gene feature", [q.get("gene") for k, q in b if k == "gene"], ["rps7", "ycf1", "rps7", "trnH-GUG"])
check("... and on no product feature", [k for k, q in b if k != "gene" and "gene" in q], [])
check("products are kept", [q.get("product") for k, q in b if k != "gene"], ["rps7 protein", "rps7 protein", "tRNA-His"])
check("the pseudogene stays marked", ["pseudo" in q for k, q in b if k == "gene"], [False, True, False, False])

print("4. locus_tag with a registered prefix")
d, _, _ = outputs("a", "a", locus_tag_prefix="ABC12"); b = blocks(d / "a.tbl")
check("one number per gene, in order", [q.get("locus_tag") for k, q in b if k == "gene"], ["ABC12_0001", "ABC12_0002", "ABC12_0003", "ABC12_0004"])
check("only on gene features", [k for k, q in b if k != "gene" and "locus_tag" in q], [])
def prefix(x):
    try: return cli.locus_tag_prefix(x)
    except argparse.ArgumentTypeError: return None
check("accepted", [prefix(x) for x in ("ABC", "A1C", "abc", "A" * 12)], ["ABC", "A1C", "abc", "A" * 12])
check("refused", [prefix(x) for x in ("AB", "1AB", "A" * 13, "AB_C", "AB-C", "ABC ", "ABC\n", "", "ÀBC")], [None] * 9)

print("5. The option reaches the table")
import plastanno.pipeline as pipeline                                          # noqa: E402
seen = {}; pipeline.run, keep = lambda **k: seen.update(k), pipeline.run
need, cli._require_database = cli._require_database, lambda: None
def command(*a):
    seen.clear(); argv, sys.argv = sys.argv, ["plastanno", *a]
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()): cli.main()
    except SystemExit as e: return e.code
    finally: sys.argv = argv
    return seen.get("locus_tag_prefix")
fa = os.path.join(tempfile.mkdtemp(), "x.fasta"); open(fa, "w").write(">x\nACGT\n")
check("run --locus-tag-prefix", command("run", fa, "--locus-tag-prefix", "ABC"), "ABC")
check("without it", (command("run", fa), "locus_tag_prefix" in seen), (None, True))
check("a wrong one stops before the run", (command("run", fa, "--locus-tag-prefix", "A_B"), seen), (2, {}))
pipeline.run, cli._require_database = keep, need
import inspect                                                                 # noqa: E402
check("the pipeline hands it to the writers", bool(re.search(r"write_all\((?:(?!\n    \)).)*locus_tag_prefix\s*=\s*locus_tag_prefix", inspect.getsource(pipeline.run), re.S)))
print("\n%d checks, %d failed" % (n, bad)); sys.exit(1 if bad else 0)
