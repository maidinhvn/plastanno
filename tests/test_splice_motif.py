#!/usr/bin/env python3
"""The ycf3 exon panel sits on the group II intron motif, and the short first exon of petB does too.

Run DIRECTLY and check $?. Exit 0 = all pass.

Until 3.1.2 two of the four ycf3 references of the exon panel, and the exon-length template, had
intron 1 two bases downstream of GTGYG...AY, and refine_splice copied that shift onto genes
whose junctions the alignment had placed correctly. petB lost a lysine where the protein reads
MSKIYDW: an 8 bp first exon (MSVYDW) resembled more reference N-termini than the true 6 bp one.
petB, petD and rpl16 without an intron, as in some non-angiosperms, were given a false one.
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from plastanno.core.feature import Feature                                   # noqa: E402
from plastanno.annotate import special_cases as SC                           # noqa: E402
from plastanno.paths import config_dir                                       # noqa: E402

FAIL, RUN = [], [0]


def check(label, got, want):
    RUN[0] += 1
    ok = got == want
    print("  %-76s %s" % (label, "ok" if ok else "FAIL got=%r want=%r" % (got, want)))
    if not ok:
        FAIL.append(label)


print("--- the ycf3 panel and its template ---")
panel, head = {}, None
for line in open(str(config_dir() / "boundary_db" / "exons.fasta")):
    if line.startswith(">"):
        head = tuple(line[1:].split()[0].split("|"))
        panel[head] = ""
    else:
        panel[head] += line.strip()
ycf3 = {k[1:]: v for k, v in panel.items() if k[0] == "ycf3"}
check("four references of three exons", len(ycf3), 12)
check("every exon 1 ends before the motif (124 bp)", sorted({len(v) for k, v in ycf3.items() if k[0] == "e0"}), [124])
check("every exon 2 starts after it (230 bp)", sorted({len(v) for k, v in ycf3.items() if k[0] == "e1"}), [230])
check("each reference reads as one open frame, ATG to stop",
      [r for r in "0123" if not (lambda p: p[0] == "M" and p.endswith("*") and "*" not in p[:-1])(
          SC._translate("".join(ycf3[("e%d" % i, r)] for i in range(3))))], [])
meta = json.load(open(str(config_dir() / "boundary_db" / "meta.json")))
check("ycf3 keeps its own ends", (meta["ycf3"].get("n_exons"), meta["ycf3"].get("keep_ends")), (3, True))
tpl = json.load(open(str(config_dir() / "exon_templates.json")))["ycf3"]["exon_lens"]
check("the template has the same exons 1 and 2", (124 in tpl, 230 in tpl, 126 in tpl, 228 in tpl), (True, True, False, False))

print("--- the motif ---")
M = SC._on_groupii_motif
check("GTGYG...AY", [M("GTGCG", "AC"), M("GTGTG", "AT")], [True, True])
check("anything else is off it",
      [M("GTGAC", "AT"), M("GTGCG", "AG"), M("GCGAT", "GG"), M("GTGTA", "AC"), M("GTG", "AT"), M("", "")], [False] * 6)

print("--- petB: MSKIYDW, a 6 bp first exon ---")
COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(COMP)[::-1]
# the reference N-termini read MSKVYDW, as most of petB's do
PROFILE = ([("MSKVYDWFEERL", 52), ("MGKVYDWFEERL", 30), ("MGRVYDWFEERL", 7)], 89)
BODY = "GATTGGTTCGAAGAACGTCTT" + "GCC" * 60 + "TAA"
EXON2 = "AAAATCTAT" + BODY                                     # K I Y D W F E E R L ...
PRE = "GCC" * 200
INTRON = "GTGTGACTTG" + "GCC" * 80 + "TCAAT"                    # GTGTG ... AT
GENE = "ATGAGT" + INTRON + EXON2
SEQ = PRE + GENE + "GCC" * 60
L = len(SEQ)
E1, E2, END = len(PRE), len(PRE) + 6 + len(INTRON), len(PRE) + len(GENE)
MEDIAN = (6 + len(EXON2)) // 3 - 1


def call(seq, s, e, strand):
    f = Feature(gene_name="petB", gene_type="CDS", start=s, end=e, strand=strand, engine="B", flag="HIGH")
    f.exons = []
    done = SC._recover_first_exon(f, seq, PROFILE, MEDIAN)
    return done, sorted(f.exons)


want = [(E1, E1 + 6), (E2, END)]
wrong = "ATGAGTGT" + EXON2[5:]
check("the 8 bp alternative is a clean ORF, and its N-terminus is better supported",
      (SC._score_spliced(wrong, PROFILE, MEDIAN)[0],
       SC._score_spliced(wrong, PROFILE, MEDIAN)[1] > SC._score_spliced("ATGAGT" + EXON2, PROFILE, MEDIAN)[1]), (True, True))
check("plus strand: 6 bp, on the motif", call(SEQ, E2 - 6, END, 1), (True, want))
check("minus strand: the mirror image", call(rc(SEQ), L - END, L - (E2 - 6), -1),
      (True, sorted((L - e, L - s) for s, e in want)))

print("--- a gene without an intron gets none ---")
whole = "ATGAGTAAAGTTTAT" + BODY
seq2 = PRE[:300] + "ATGTCGGA" + "GTATGC" + "GCC" * 90 + whole + "GCC" * 60
s2 = seq2.index(whole)
PROFILE_W = ([("MSKVYDWFEERL", 52)], 52)
f = Feature(gene_name="petB", gene_type="CDS", start=s2, end=s2 + len(whole), strand=1, engine="B", flag="HIGH")
f.exons = []
decoy = "ATGTCGGA" + whole[5:]
check("a decoy split passes the old conditions",
      (SC._score_spliced(decoy, PROFILE_W, len(whole) // 3 - 1)[0], seq2[s2 + 3:s2 + 5]), (True, "AG"))
check("the complete ORF stays whole", (SC._recover_first_exon(f, seq2, PROFILE_W, len(whole) // 3 - 1), f.exons), (False, []))

print("\n%d checks, %d failed" % (RUN[0], len(FAIL)))
sys.exit(1 if FAIL else 0)
