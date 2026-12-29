"""Gene identity for benchmark scoring, comparable across annotators.

Why this exists
---------------
The three-way comparison matched features by positional overlap alone and then
asked whether the exon coordinates agreed. That measures **coordinate recovery**,
not annotation: a tRNA given the wrong identity but placed where another tRNA
belongs still scored as exact. Any claim about annotation accuracy needs identity
in the test.

The hazard in adding it is the mirror image of the original mistake. Chloe, PGA
and the reference files do not share a naming convention -- the same references
write both `16S ribosomal RNA` and `rrn16`, sometimes in the same corpus -- so a
naive string comparison would score a convention difference as a biological
error, and would measure naming instead of accuracy.

Three rules follow, and they are what this module implements:

1. Names are normalised to a canonical form before comparison.
2. When either side's name cannot be read, the locus is reported as
   **UNRESOLVED** and counted in its own bucket. It is never counted as a
   mismatch, because a tool that omits a qualifier has not made a biological
   error.
3. Nothing is guessed. A name outside the known vocabulary is returned as-is,
   lowercased, and two unknown names still have to match each other exactly.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from gene_naming import classify_trna, RESOLVED          # noqa: E402

UNRESOLVED = "UNRESOLVED"

# ---------------------------------------------------------------------------
# rRNA. This is where conventions diverge most: a reference may say
# "16S ribosomal RNA", "rrn16", "rrn16S" or "16S rRNA" for one gene, and the
# 4.5S gene is written "rrn4.5", "4.5S ribosomal RNA" or "rrn45".
# ---------------------------------------------------------------------------
_RRNA_SIZE = re.compile(r"(\d+(?:\.\d+)?)\s*s?\b")
_RRNA_CANON = {"16": "rrn16", "23": "rrn23", "5": "rrn5", "4.5": "rrn4.5",
               "45": "rrn4.5"}


def canon_rrna(name):
    """`16S ribosomal RNA`, `rrn16`, `16S rRNA` -> `rrn16`."""
    if not name:
        return UNRESOLVED
    t = str(name).strip().lower()
    t = t.replace("ribosomal rna", " ").replace("rrna", " ").replace("rrn", " ")
    m = _RRNA_SIZE.search(t)
    if not m:
        return UNRESOLVED
    size = m.group(1).rstrip(".")
    return _RRNA_CANON.get(size, "rrn" + size)


# ---------------------------------------------------------------------------
# CDS. Synonyms only where two names denote the same gene; never a guess.
# The pairs below are the ones this project already handles in
# annotate/special_cases.py, plus the orthography that differs between tools.
# ---------------------------------------------------------------------------
# Both spellings of each pair are in active circulation: RefSeq entries of
# different vintages use different ones. The audit
# (benchmark_v3/h2h_locked/IDENTITY_AUDIT.txt) found ycf3/pafI alone accounted
# for 7 of ~20 sampled "identity errors", none of which were errors.
_CDS_SYN = {
    "clpp1": "clpp",
    "psbn": "pbf1",          # renamed gene, both spellings in circulation
    "ycf3": "pafi",          # photosystem I assembly factor I
    "ycf4": "pafii",         # photosystem I assembly factor II
    # psbZ carries three names in active circulation. NCBI uses the combined
    # form psbZ/lhbA; CDD records ycf9 as the original synonym; the ycf9 product
    # was shown experimentally to be the PsbZ subunit of photosystem II. All
    # three are one gene, and `lhbA` was costing 280 reference loci a flat 0%
    # for every tool that writes psbZ.
    "ycf9": "psbz",
    "lhba": "psbz",
    "ycf10": "cema",
    # Found by scripts/benchmark/mismatch_table.py as recurring disagreements
    # that appear in BOTH directions -- the signature of a naming convention
    # rather than an error. All three are established plastid renamings:
    # psbG was reassigned from photosystem II to the NDH complex as ndhK, ycf5
    # is ccsA (cytochrome c biogenesis) and ycf6 is petN.
    "psbg": "ndhk",
    "ycf5": "ccsa",
    "ycf6": "petn",
    "ycf1a": "ycf1", "ycf1b": "ycf1",
    "rps12a": "rps12", "rps12b": "rps12",
    "infa": "infa",
}
_CDS_STRIP = re.compile(r"[\s_]+")


def canon_cds(name):
    """Lowercase, strip, and apply the synonym table. Unknown names pass through.

    Combined forms are handled: NCBI writes `psbZ/lhbA` and this corpus also
    contains `ycf10/cemA`, where both halves name the same gene. Each half is
    resolved and, if they agree, that is the answer; a slash between two
    genuinely different genes yields UNRESOLVED rather than an arbitrary pick.
    """
    if not name:
        return UNRESOLVED
    raw = str(name).strip()
    if "/" in raw:
        halves = [h for h in (canon_cds(x) for x in raw.split("/")) if h]
        resolved = {h for h in halves if h != UNRESOLVED}
        return resolved.pop() if len(resolved) == 1 else UNRESOLVED
    t = _CDS_STRIP.sub("", raw.lower())
    if not t:
        return UNRESOLVED
    # a product description rather than a gene symbol carries no comparable name
    if len(t) > 24 or " protein" in str(name).lower():
        return UNRESOLVED
    return _CDS_SYN.get(t, t)


# ---------------------------------------------------------------------------
# tRNA, via the four-axis classifier this project already uses. Two tRNA agree
# when family and anticodon agree; either side unresolved on either axis makes
# the comparison UNRESOLVED rather than a mismatch.
# ---------------------------------------------------------------------------
def canon_trna(quals):
    c = classify_trna(quals)
    if c["family_status"] != RESOLVED:
        return UNRESOLVED
    fam = c["family"]
    if c["anticodon_status"] != RESOLVED or not c["direct_anticodon"]:
        return UNRESOLVED
    role = ""
    if fam == "M" and c["role_status"] == RESOLVED and c["functional_role"]:
        role = "/" + str(c["functional_role"])
    return "trn%s-%s%s" % (fam, c["direct_anticodon"], role)


def canon(ftype, quals):
    """Canonical identity for a feature, or UNRESOLVED.

    `quals` is a GenBank-style dict of lists. A GFF attribute dict is accepted
    by wrapping each value in a list before calling.
    """
    if ftype == "tRNA":
        return canon_trna(quals)
    first = None
    for key in ("gene", "product", "standard_name"):
        vals = quals.get(key) or []
        if vals and vals[0]:
            first = vals[0]
            break
    if first is None:
        return UNRESOLVED
    return canon_rrna(first) if ftype == "rRNA" else canon_cds(first)


def agree(a, b):
    """(verdict, comparable) for two canonical identities.

    `comparable` is False when either side is UNRESOLVED, which puts the locus in
    its own bucket instead of scoring it wrong.
    """
    if a == UNRESOLVED or b == UNRESOLVED:
        return (False, False)
    return (a == b, True)
