#!/usr/bin/env python3
"""What the user hands over: the input file, the reference database, the names in the output.

Each case once gave a wrong or empty result without a word, or a Python traceback.
"""
import contextlib, io, json, os, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from plastanno import __version__, cli, paths, pipeline as P                 # noqa: E402
from plastanno.identify import closest_rel, external as X                    # noqa: E402
from plastanno.output import writers as W                                    # noqa: E402

RUN, FAIL = [0], []


def check(label, got, want=True):
    RUN[0] += 1
    ok = got == want
    print("  %-78s %s" % (label, "ok" if ok else "FAIL got=%r want=%r" % (got, want)))
    if not ok:
        FAIL.append(label)


tmp = Path(tempfile.mkdtemp())

print("1. the input file")


def read(data, name="x.fasta"):
    """The sequence, or the message of the InputError."""
    path = tmp / name
    path.write_bytes(data)
    try:
        return str(P.read_genome(str(path)).seq)
    except P.InputError as e:
        return "ERROR: " + str(e).replace(str(path), "FILE")


check("a plain file", read(b">a b\nACGT\nNNAC\n"), "ACGTNNAC")
check("Windows line ends", read(b">a\r\nACGT\r\nAC\r\n"), "ACGTAC")
check("lower case is kept for the pipeline to raise", read(b">a\nacgt\n"), "acgt")
check("the byte-order mark of some editors", read(b"\xef\xbb\xbf>a\nACGT\n"), "ACGT")
check("empty lines before the first name", read(b"\n\n>a\nACGT\n"), "ACGT")
check("all IUPAC codes", read(b">a\nACGTRYSWKMBDHVNacgtryswkmbdhvn\n")[:5], "ACGTR")
for what, data, word in (("RNA letters", b">a\nACGU\n", "'U' (1)"), ("alignment gaps", b">a\nAC--GT\n", "'-' (2)"),
                         ("a protein", b">a\nMTAILERR\n", "'E' (1)"), ("a final asterisk", b">a\nACGT*\n", "'*' (1)"),
                         ("position numbers", b">a\n1 ACGT\n", "'1' (1)")):
    got = read(data)
    check("%s: says what it found" % what, got.startswith("ERROR: FILE is not a DNA sequence") and word in got)
check("a GenBank file", read(b"LOCUS       X\n").startswith("ERROR: FILE is not a FASTA file"))
check("a sequence without a name", read(b"ACGTACGT\n").startswith("ERROR: FILE is not a FASTA file"))
check("a compressed file", "unpack it first" in read(b"\x1f\x8b\x08\x00\xff\xfe\x00"))
check("an empty file", "holds no sequence" in read(b""))
check("two sequences", "holds 2 sequences" in read(b">a\nAC\n>b\nAC\n"))
try:
    P.read_genome(str(tmp)); got = ""
except P.InputError as e:
    got = str(e)
check("a directory", "is a directory; use 'plastanno batch'" in got)

print("2. the reference database")
db = tmp / "db"
for name in paths._DB_FILES:
    (db / name).parent.mkdir(parents=True, exist_ok=True)
    (db / name).write_text("x")
os.environ["PLASTANNO_DB"] = str(db)


def preflight():
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        try:
            cli._require_database()
        except SystemExit as e:
            return e.code, out.getvalue()
    return 0, out.getvalue()


check("a complete database passes in silence", preflight(), (0, ""))
for name in paths._DB_FILES[1:]:
    (db / name).unlink()
    code, text = preflight()
    check("without %s" % name, (code, name in text, "fetch-db --force" in text), (1, True, True))
    (db / name).write_text("x")
(db / paths._DB_FILES[0]).unlink()
check("without any database, the message of before", "reference database not found" in preflight()[1])
real = {l.split()[1][2:] for l in open(ROOT / "database_CHECKSUMS.sha256")}
check("every file asked for is in the published database", [n for n in paths._DB_FILES if n not in real], [])
parts = {n.split("/")[0] for n in real if "/" in n} - {"boundary_db"}          # boundary_db is in the package
check("and every part of it is asked for", {n.split("/")[0] for n in paths._DB_FILES}, parts)

print("3. the message of a program that fails")


def fail(script):
    try:
        X.run_tool([sys.executable, "-c", script])
    except X.ToolError as e:
        return str(e).split(": ", 1)[1]


check("the line with the reason, not the last one",
      fail("import sys; sys.stderr.write('** FATAL ERROR **: bad symbol\\nexiting ...\\n'); sys.exit(1)"),
      "** FATAL ERROR **: bad symbol")
check("the last line when none names an error", fail("import sys; sys.stderr.write('a\\nb\\n'); sys.exit(1)"), "b")
check("nothing said", fail("import sys; sys.exit(3)"), "no message")

print("4. relatives: BLAST reads the sequence, not the user's file")
seen = {}


class Done:
    stdout = "NC_1.1\t99\t98\t500\nNC_1.1\t90\t98\t400\nNC_2.1\t95\t90\t300\n"


def fake(cmd, timeout=None):
    seen["file"] = cmd[cmd.index("-query") + 1]
    seen["text"] = open(seen["file"]).read()
    return Done


closest_rel.run_tool, keep = fake, closest_rel.run_tool
rel = closest_rel.find_closest_relatives(genome_seq="ACGT", blast_db="db", gene_catalog={})["relatives"]
closest_rel.run_tool = keep
check("the sequence is handed over", seen["text"], ">query\nACGT\n")
check("the temporary file is removed", os.path.exists(seen["file"]), False)
check("one line per relative, in order", [r["accession"] for r in rel], ["NC_1", "NC_2"])

print("5. names and versions in the output")
from plastanno.core.feature import Feature                                    # noqa: E402
feats = [Feature(gene_name="rrn5", gene_type="rRNA", product="5S ribosomal RNA", start=5, end=126, strand=1, engine="B")]


def note(prefix, accession):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        W.write_all(feats, "ACGT" * 100, accession, 400, {"LSC": (0, 400)}, [], tmp, prefix, no_plot=True)
    return "give table2asn s1.fsa" in out.getvalue()


check("the output has the name of the FASTA file: nothing to say", note("s1", "s1"), False)
check("another name: said, because table2asn matches by name", note("s1", "contig_1"), True)
check("the report names the version", "Version    : %s\n" % __version__ in open(tmp / "s1.report").read())
P._write_provenance(tmp, "s1", "pooled", 400, 1, str(tmp / "x.fasta"))
check("so does the provenance file", json.load(open(tmp / "s1.provenance.json"))["plastanno_version"], __version__)
site = tmp / "home" / "env" / "plastanno"
site.mkdir(parents=True)
if subprocess.run(["git", "init", "-q", str(tmp / "home")], capture_output=True).returncode == 0:
    g = lambda *a: subprocess.run(["git", "-C", str(tmp / "home"), "-c", "user.name=t", "-c", "user.email=t@t", *a],
                                  capture_output=True)
    (tmp / "home" / "f").write_text("x"); g("add", "f"); g("commit", "-qm", "x")
    P.__file__, keep = str(site / "pipeline.py"), P.__file__
    P._write_provenance(tmp, "s2", "pooled", 400, 1, str(tmp / "x.fasta"))
    P.__file__ = keep
    check("the commit of another repository is not taken for ours",
          json.load(open(tmp / "s2.provenance.json"))["plastanno_commit"], None)

print("6. two different models of one gene that rank equally")
import random                                                                # noqa: E402
from plastanno.core import reconcile as R                                    # noqa: E402
rng = random.Random(6)
g = "".join(rng.choice("ACGT") for _ in range(9000))
CAT = {"rps4": {"expected_len": 600}}


def tie(order):
    two = [Feature(gene_name="rps4", gene_type="CDS", start=s, end=s + 600, strand=1, engine="B", s_model=0.9)
           for s in (3000, 3030)]
    return R._select_pooled(two[::order], CAT, {"LSC": (0, 9000)}, g)


got = tie(1)
check("one is written, not both", len(got), 1)
check("the same one whatever their order", (got[0].start, got[0].end), (lambda f: (f.start, f.end))(tie(-1)[0]))
check("the other is recorded, the call is for review", (len(got[0].alternatives), got[0].flag), (1, "NEEDS_REVIEW"))

print("\n%d checks, %d failed" % (RUN[0], len(FAIL)))
sys.exit(bool(FAIL))
