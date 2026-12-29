"""Canonical tRNA naming for plastome benchmark scoring.

Identity is resolved along FOUR INDEPENDENT AXES, each with its own status, so a
reference that is partly informative is not forced into a single verdict:

    family           amino acid                     RESOLVED / UNRESOLVED / CONFLICT
    anticodon        the triplet                    RESOLVED / UNRESOLVED / CONFLICT
    functional_role  initiator vs elongator (Met)   RESOLVED / UNRESOLVED / CONFLICT
    convention       how the triplet was written    DIRECT / INFERRED / NA

A reference saying only "trnG" resolves family but not anticodon, so it counts in
the locus and family denominators and is excluded from the anticodon one. Nothing
is ever guessed: anything that cannot be resolved is UNRESOLVED.

trnM-CAU and trnfM-CAU share family M and anticodon CAU and differ only on
functional_role. trnI-CAU is a different amino acid and never merges with either.

Reverse-complement (codon-style) labels are NOT applied to the primary result.
`direct_anticodon` is what the reference literally states; `inferred_anticodon` is
the reverse-complement reading, offered separately so a sensitivity analysis can
run with and without it. Primary endpoints use `direct_anticodon` only.

/anticodon is authoritative: when it yields a valid triplet, a disagreeing
free-text label is recorded in `conflicts` as metadata and does not override it.
"""

import re

AA3 = {"ala":"A","arg":"R","asn":"N","asp":"D","cys":"C","gln":"Q","glu":"E",
       "gly":"G","his":"H","ile":"I","leu":"L","lys":"K","met":"M","phe":"F",
       "pro":"P","ser":"S","thr":"T","trp":"W","tyr":"Y","val":"V","sec":"U"}

# Plastid tRNA isoacceptors of land plants, used only to recognise a triplet as an
# anticodon. Provisional list pending a cited ontology; a triplet outside it is
# reported OUT_OF_ONTOLOGY, never silently reinterpreted.
KNOWN_ISOACCEPTORS = {
    "A":{"UGC"},"C":{"GCA"},"D":{"GUC"},"E":{"UUC"},"F":{"GAA"},
    "G":{"UCC","GCC"},"H":{"GUG"},"I":{"GAU","CAU"},"K":{"UUU"},
    "L":{"CAA","UAG","UAA"},"M":{"CAU"},"N":{"GUU"},"P":{"UGG"},
    "Q":{"UUG"},"R":{"ACG","UCU"},"S":{"GCU","UGA","GGA"},
    "T":{"GGU","UGU"},"V":{"GAC","UAC"},"W":{"CCA"},"Y":{"GUA"},
}
_COMP = {"A":"U","U":"A","G":"C","C":"G"}

# 'tRNA-Xxx' — the three letters must BE an amino acid code, otherwise this is not
# a tRNA-Xxx label at all. Without that check 'trnA-UGC' parses as tRNA + 'UGC'.
_RE_AALABEL = re.compile(r"\bt?rna[- ]?(f?[a-z]{3})\b", re.I)
# 'trnX' / 'trnfM', optionally followed by a triplet.
# The (?![a-z]) stops "trn"+letter from being read out of a LONGER word. Without
# it "trnascan_call=..." in a note parses as trn + A and reports alanine, which
# conflicted with the real family on every Plastanno-annotated tRNA and would trip
# on any reference note that merely cites tRNAscan-SE.
_RE_TRN     = re.compile(r"\btrn(fm|f?[a-z])(?![a-z])(?:[-_( ]\s*([acgtu]{3})\b)?", re.I)
# a triplet in parentheses or after a dash, attached to a tRNA label
_RE_ATTACHED= re.compile(r"(?:trn[a-z]{1,3}|rna-[a-z]{3})[-_( ]+\s*([acgtu]{3})\b", re.I)
_RE_ANTIC_AA  = re.compile(r"aa:\s*([A-Za-z]{3})", re.I)
_RE_ANTIC_SEQ = re.compile(r"seq:\s*([acgtu]{3})", re.I)
_RE_INIT  = re.compile(r"\bf-?met\b|\bformyl|\binitiator\b|\btrnfm\b", re.I)
_RE_ELONG = re.compile(r"\belongator\b|\btrnm[-_( ]", re.I)

RESOLVED, UNRESOLVED, CONFLICT = "RESOLVED", "UNRESOLVED", "CONFLICT"


def _rc(s):
    try:    return "".join(_COMP[c] for c in reversed(s))
    except KeyError: return ""


def _norm(t):
    return t.upper().replace("T", "U")


def _parse_free_label(text):
    """(family, triplet, initiator) from one free-text label; any may be None."""
    fam = trip = None
    init = bool(_RE_INIT.search(text))
    m = _RE_AALABEL.search(text)
    if m:
        tag = m.group(1).lower()
        base = tag[1:] if tag.startswith("f") and tag[1:] in AA3 else tag
        if base in AA3:
            fam = AA3[base]
            if tag.startswith("f"):
                init = True
    if fam is None:
        m = _RE_TRN.search(text)
        if m:
            tag = m.group(1).lower()
            if tag == "fm":
                fam, init = "M", True
            elif len(tag) == 1:
                fam = tag.upper()
            if m.group(2):
                trip = _norm(m.group(2))
    if trip is None:
        m = _RE_ATTACHED.search(text)
        if m:
            trip = _norm(m.group(1))
    return fam, trip, init


def classify_trna(quals):
    """Four-axis identity of a tRNA feature. Never guesses."""
    out = dict(family=None, family_status=UNRESOLVED,
               raw_triplet=None, direct_anticodon=None, inferred_anticodon=None,
               anticodon_status=UNRESOLVED, convention="NA",
               functional_role=None, role_status=UNRESOLVED, conflicts=[])

    fams, trips, init, elong = {}, {}, False, False
    for key in ("gene", "product", "standard_name", "gene_synonym", "note"):
        for v in quals.get(key, []):
            if not v:
                continue
            f, t, i = _parse_free_label(v)
            init  = init  or i
            elong = elong or bool(_RE_ELONG.search(v))
            if f: fams.setdefault(f, set()).add("/" + key)
            # every triplet in the string, not just the first: a note listing two
            # neighbouring genes must register as a conflict, not silently pick one
            for m in _RE_TRN.finditer(v):
                if m.group(2): trips.setdefault(_norm(m.group(2)), set()).add("/" + key)
            for m in _RE_ATTACHED.finditer(v):
                trips.setdefault(_norm(m.group(1)), set()).add("/" + key)
            if t: trips.setdefault(t, set()).add("/" + key)

    # /anticodon is authoritative for both axes when it parses.
    anticodon_seq = None
    for v in quals.get("anticodon", []):
        m = _RE_ANTIC_AA.search(v or "")
        if m and m.group(1).lower() in AA3:
            fams.setdefault(AA3[m.group(1).lower()], set()).add("/anticodon")
        m = _RE_ANTIC_SEQ.search(v or "")
        if m:
            anticodon_seq = _norm(m.group(1))

    # ---- family -------------------------------------------------------------
    if "/anticodon" in {s for ss in fams.values() for s in ss} and len(fams) > 1:
        auth = [f for f, s in fams.items() if "/anticodon" in s]
        out["conflicts"].append("family: /anticodon says %s, free text says %s"
                                % (auth, sorted(set(fams) - set(auth))))
        out["family"], out["family_status"] = auth[0], CONFLICT
    elif len(fams) > 1:
        out["conflicts"].append("family disagreement: " + ", ".join(sorted(fams)))
        out["family_status"] = CONFLICT
    elif fams:
        out["family"], out["family_status"] = next(iter(fams)), RESOLVED
    family = out["family"]

    # ---- functional role (Met only) -----------------------------------------
    if family == "M":
        if init and elong:
            out["conflicts"].append("role: initiator and elongator markers both present")
            out["role_status"] = CONFLICT
        elif init:
            out["functional_role"], out["role_status"] = "INITIATOR", RESOLVED
        elif elong:
            out["functional_role"], out["role_status"] = "ELONGATOR", RESOLVED
    else:
        out["role_status"] = "NA"

    # ---- anticodon -----------------------------------------------------------
    if anticodon_seq:
        out["raw_triplet"] = anticodon_seq
        others = set(trips) - {anticodon_seq}
        if others:
            out["conflicts"].append("triplet: /anticodon %s vs free text %s"
                                    % (anticodon_seq, sorted(others)))
        chosen = anticodon_seq
    elif len(trips) > 1:
        out["conflicts"].append("multiple triplets: " + ", ".join(sorted(trips)))
        out["anticodon_status"] = CONFLICT
        return out
    elif trips:
        chosen = next(iter(trips)); out["raw_triplet"] = chosen
    else:
        return out

    known = KNOWN_ISOACCEPTORS.get(family or "", set())
    if chosen in known:
        out["direct_anticodon"], out["anticodon_status"], out["convention"] = \
            chosen, RESOLVED, "DIRECT"
    elif _rc(chosen) in known:
        # codon-style label: recorded, NOT applied to the primary result
        out["inferred_anticodon"], out["anticodon_status"], out["convention"] = \
            _rc(chosen), UNRESOLVED, "INFERRED"
    else:
        out["anticodon_status"], out["convention"] = UNRESOLVED, "OUT_OF_ONTOLOGY"
    return out
