"""Boundary refinement for intron-bearing tRNA, by glocal exon alignment.

Why this exists
---------------
Intron-bearing tRNA are the tool's worst class by a wide margin: 18.7% of them
have exactly right coordinates against 86.6% for intron-free ones, and that one
class accounts for the whole tRNA deficit against PGA. Detection is not the
problem -- ARAGORN has a call at essentially every such locus -- the boundaries
are.

Two routes were measured and closed before this one:

  benchmark_v3/intron_twopass/   tRNAscan-SE does not find these introns at all.
                                 What it calls an intron is 15-40 bp; a plastid
                                 group II intron is 700-950 bp.
  benchmark_v3/groupII_probe/    No Rfam group II model spans one. They are
                                 domain models of CLEN 77-225, and 0 of 70 test
                                 introns had both ends placed by a CM hit.

This route does not model the intron at all, and that is the point. The exons
are the conserved object; the intron is simply the gap between them. Only seven
plastid tRNA carry these introns, and `database/exon_db/` already holds ~50,000
well-formed reference exon pairs for exactly those seven.

Why not BLAST, which is already wired up
----------------------------------------
BLAST is a *local* aligner. An HSP ends where similarity tails off, not where
the exon ends -- which is precisely the error being measured. Here each
reference exon is instead required to align end to end (global on the query,
free ends on the genome), so the boundary is set by reference geometry.

Why the donors vote
-------------------
A single donor imposes its own exon lengths on the target, and raw alignment
score actively *prefers* the longer donor because it collects more matches. On
Arabidopsis: best single donor by raw score 0/8 loci exact, by length-normalised
score 2/8, by vote 4/8. Donors therefore vote per coordinate over the
better-scoring half of the placements.

Measured, criteria locked first, in `benchmark_v3/intron_glocal/`: 18.7% ->
61.8% exact over 395 loci in 60 development genomes, with outer-exact rising
71.4% -> 91.9% so junctions are not being fixed by moving the locus. Removing
every donor from the test genome's own genus gives 62.5%, so this is
generalisation and not a near-self hit.
"""
import re
from collections import Counter, defaultdict
from pathlib import Path

from Bio import Align

from ..core import coords as _coords
from ..core.feature import Feature

# The complete set. Plastid group II introns in tRNA occur in these genes and
# no others, which is what makes this a closed catalogue rather than a de novo
# prediction problem.
INTRON_TRNA_GENES = frozenset((
    "trnA-UGC", "trnI-GAU", "trnL-UAA", "trnK-UUU",
    "trnV-UAC", "trnG-UCC", "trnG-GCC",
))

# Reference files sometimes carry the bare name. Anticodon-less forms map to the
# only intron-bearing member of their family.
_BARE = {"trnA": "trnA-UGC", "trnI": "trnI-GAU", "trnL": "trnL-UAA",
         "trnK": "trnK-UUU", "trnV": "trnV-UAC"}

PAD           = 200     # window grown around the existing call, each side
N_DONORS      = 40      # donors sampled per locus, spread across the DB
MIN_INTRON    = 250     # bp; the shortest plastid tRNA group II intron seen
MAX_INTRON    = 1300    # bp; trnI-GAU's is the longest of the six short ones, ~950 bp
MAX_INTRON_K  = 6000    # bp; trnK-UUU's carries matK: 2.5 kb as a rule, up to 5.4 kb seen
MIN_SPLICED   = 60      # a mature tRNA is 70-80 nt
MAX_SPLICED   = 100
VOTE_FRACTION = 0.5     # share of best-scoring placements that get a vote

_RC = str.maketrans("ACGTacgtN", "TGCAtgcaN")

_ALN = Align.PairwiseAligner()
_ALN.mode = "global"
_ALN.match_score = 2.0
_ALN.mismatch_score = -1.0
_ALN.open_gap_score = -4.0
_ALN.extend_gap_score = -1.0
# Glocal: the query (a reference exon) must be consumed end to end, while the
# target (the genome window) may overhang at both ends for free.
#
# In Biopython a target overhang is an END GAP IN THE QUERY, so it is
# query_end_gap_score that must be free. With the two swapped, a placement that
# is exactly right scores -22 instead of +20 and comes back as three scattered
# blocks -- which is how this was first written, and it reported 0 of 8.
#
# Biopython renamed both attributes (query_end_gap_score -> end_deletion_score,
# target_end_gap_score -> end_insertion_score) and warns on the old spelling.
# Set the new names where they exist so a correct configuration does not print
# a deprecation warning on every run.
try:
    _ALN.end_deletion_score = 0.0
    _ALN.end_insertion_score = -1000.0
except AttributeError:                            # Biopython < 1.84
    _ALN.query_end_gap_score = 0.0
    _ALN.target_end_gap_score = -1000.0

_DONOR_CACHE = {}


def _rc(s):
    return s.translate(_RC)[::-1]


def canonical_gene(name):
    """Map a tRNA name onto its intron-bearing form, or None if it has none.

    `trnG` is deliberately absent from `_BARE`: both trnG-UCC and trnG-GCC
    exist and only one of them carries the intron, so a bare `trnG` is not
    resolvable and is left alone.
    """
    if not name:
        return None
    n = str(name).strip()
    if n in INTRON_TRNA_GENES:
        return n
    if "-" not in n:
        return _BARE.get(n)
    return None


def load_donors(exon_db):
    """Well-formed reference exon pairs from the exon DB, grouped by gene.

    `exon_db` is the BLAST db prefix used elsewhere in Engine B; the FASTA sits
    beside it. Parsed by hand rather than through Biopython because this is
    137k short records read once per process, and cached for the same reason.

    Entries are filtered to plausible geometry. The DB also contains a small
    number of malformed over-long templates -- see the note in
    `blast_intron_trna`, where BLAST's default `-max_target_seqs` makes the tool
    depend on them. Nothing here depends on them, and they are dropped.
    """
    key = str(exon_db)
    if key in _DONOR_CACHE:
        return _DONOR_CACHE[key]

    fa = Path(str(exon_db))
    if fa.suffix != ".fasta":
        fa = fa.with_suffix(".fasta")
    pairs = defaultdict(dict)
    if fa.exists():
        sid, buf = None, []

        def _flush():
            if sid is None:
                return
            try:
                head, ex = sid.rsplit("_", 1)      # NC_084135_trnK-UUU , e1
                acc, gene = head.rsplit("_", 1)    # NC_084135 , trnK-UUU
            except ValueError:
                return
            if ex in ("e1", "e2"):
                pairs[(acc, gene)][ex] = "".join(buf).upper()

        with open(fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    _flush()
                    sid, buf = line[1:].split()[0], []
                else:
                    buf.append(line.strip())
        _flush()

    out = defaultdict(list)
    for (acc, gene), d in pairs.items():
        if gene not in INTRON_TRNA_GENES:
            continue
        a, b = d.get("e1"), d.get("e2")
        if not a or not b:
            continue
        if not (MIN_SPLICED <= len(a) + len(b) <= MAX_SPLICED):
            continue
        if not (15 <= len(a) <= 60 and 15 <= len(b) <= 60):
            continue
        out[gene].append((acc, a, b))

    out = dict(out)
    _DONOR_CACHE[key] = out
    return out


def _place(query, window):
    """Best glocal placement of `query` in `window`, as (score, start, end).

    `len(alignments)` is deliberately not called: for a short query against a
    long target the alignment count can be astronomically large, and asking for
    it costs more than the alignment itself.
    """
    if not query or len(window) < len(query):
        return None
    try:
        a = _ALN.align(window, query)[0]
    except (IndexError, ValueError, OverflowError):
        return None
    blocks = a.aligned[0]
    if len(blocks) == 0:
        return None
    return (float(a.score), int(blocks[0][0]), int(blocks[-1][1]))


def _max_intron(gene):
    return MAX_INTRON_K if gene == "trnK-UUU" else MAX_INTRON


def _pair_on_strand(window, e1, e2, max_intron=MAX_INTRON_K):
    """Place an exon pair on one strand. Returns (score, (s1,t1), (s2,t2))."""
    p1 = _place(e1, window)
    if p1 is None:
        return None
    p2 = _place(e2, window)
    if p2 is None:
        return None
    _, s1, t1 = p1
    _, s2, t2 = p2
    if s2 <= t1:                                  # exon 2 must follow exon 1
        return None
    if not (MIN_INTRON <= s2 - t1 <= max_intron):
        return None
    if not (MIN_SPLICED <= (t1 - s1) + (t2 - s2) <= MAX_SPLICED):
        return None
    return (p1[0] + p2[0], (s1, t1), (s2, t2))


def _placements(window, donors):
    """Every donor's placement, on both strands, in forward-window offsets.

    Scores are per aligned base so that donor length cancels; a longer donor
    otherwise wins on raw score and then imposes its own exon lengths.
    """
    rcw = _rc(window)
    L = len(window)
    out = []
    for _acc, a, b in donors:
        denom = float(len(a) + len(b)) or 1.0
        for strand in (1, -1):
            r = _pair_on_strand(window if strand == 1 else rcw, a, b)
            if r is None:
                continue
            sc, x1, x2 = r
            if strand == -1:                      # back to forward offsets
                x1, x2 = (L - x2[1], L - x2[0]), (L - x1[1], L - x1[0])
            out.append((sc / denom, x1, x2))
    return out


def _voters(placements):
    """The better-scoring half of the placements."""
    ranked = sorted(placements, key=lambda p: -p[0])
    return ranked[:max(3, int(len(ranked) * VOTE_FRACTION))]


def _vote(placements):
    """Per-coordinate mode over the better-scoring half of the placements."""
    if not placements:
        return None
    keep = _voters(placements)
    coords = []
    for j in range(4):
        c = Counter((p[1] if j < 2 else p[2])[j % 2] for p in keep)
        coords.append(c.most_common(1)[0][0])
    (s1, t1, s2, t2) = coords
    if not (s1 < t1 < s2 < t2):
        return None
    return [(s1, t1), (s2, t2)]


# In these five the intron interrupts the anticodon loop; in trnG-UCC it is in the D arm.
LOOP_INTRON_GENES = frozenset(("trnA-UGC", "trnI-GAU", "trnL-UAA", "trnK-UUU", "trnV-UAC"))
_PAIRS = frozenset(("GC", "CG", "AT", "TA", "GT", "TG"))


# A junction is moved only for a stem of at least four pairs. In 1,186 of 1,204 moves on 938 old genomes
# it had four or five. The rest were chance stems of two or three; 15 were trnL-UAA of ferns, whose
# anticodon is CAA in the DNA and becomes UAA by RNA editing.
MIN_STEM = 4


def _anticodon_stem(e1, e2, anticodon):
    """Base pairs, 0 to 5, that close a 7-nt anticodon loop once the exons are joined.

    The anticodon is positions 3 to 5 of the loop, and the loop must hold the junction.
    """
    rna, cut = e1 + e2, len(e1)
    best = 0
    for i in range(max(7, cut - 7), min(cut + 3, len(rna) - 9)):
        if rna[i:i + 3] == anticodon:
            left, right = rna[i - 7:i - 2], rna[i + 5:i + 10]
            best = max(best, sum(a + b in _PAIRS for a, b in zip(left, reversed(right))))
    return best


def _settle_junction(vote, placements, window, strand, gene):
    """Among the junctions the donors propose, the one that folds into a tRNA.

    The donors disagree on trnI-GAU: the same sequence was cut after 37 or after 42 bases,
    whichever length the sampled donors happened to carry more often. Only one of them
    leaves an anticodon arm with five pairs and a loop of seven. The vote still decides the
    outer ends, and the junction too when no proposal folds better than the voted one.
    """
    if vote is None or gene not in LOOP_INTRON_GENES:
        return vote
    anticodon = gene.split("-")[1].replace("U", "T")
    (s1, t1), (s2, t2) = vote
    left = Counter(p[1][1] for p in placements)
    right = Counter(p[2][0] for p in placements)

    def pairs(a, b):
        x, y = window[s1:a], window[b:t2]
        return _anticodon_stem(x, y, anticodon) if strand == 1 \
            else _anticodon_stem(_rc(y), _rc(x), anticodon)

    options = [(pairs(a, b), left[a] + right[b], -abs(a - t1) - abs(b - s2), a, b)
               for a in left for b in right
               if s1 < a < b < t2 and MIN_INTRON <= b - a <= _max_intron(gene)
               and MIN_SPLICED <= (a - s1) + (t2 - b) <= MAX_SPLICED]
    if not options:
        return vote
    best = max(options)
    if best[0] < MIN_STEM or best[0] <= pairs(t1, s2):
        return vote
    return [(s1, best[3]), (best[4], t2)]


def _sample(pool, n):
    """`n` donors spread across the pool rather than the first `n` of one clade."""
    if len(pool) <= n:
        return pool
    step = max(1, len(pool) // n)
    return pool[::step][:n]


def refine_intron_trna(trnas, genome_seq, exon_db, glen, diagnostics=None):
    """Replace the coordinates of intron-bearing tRNA in place.

    Writes only `.start`, `.end`, `.exons` and `.notes` on features already in
    the caller's list. It never appends, removes or reorders, so it cannot
    change the inventory -- the same property `apply_trnascan_geometry` relies
    on, and for the same reason: every step that decides which loci exist has
    already run by the time this is called.

    Returns the number of features whose coordinates changed.
    """
    diag = diagnostics if diagnostics is not None else []
    donors_by_gene = load_donors(exon_db)
    if not donors_by_gene:
        diag.append("no usable exon donors; intron refinement skipped")
        return 0

    g = str(genome_seq).upper()
    moved = 0
    seen = skipped_wrapped = no_donor = no_vote = 0

    for f in trnas:
        arcs = sorted(f.exons) if getattr(f, "exons", None) else []
        if len(arcs) != 2:
            continue
        gene = canonical_gene(getattr(f, "gene_name", None))
        if gene is None:
            continue
        seen += 1

        # An origin-crossing locus would need the window assembled from two
        # arcs and the result mapped back across the join. Rare, and getting it
        # subtly wrong would move a feature to the far side of the genome, so
        # it is left alone and counted.
        if f.start > f.end or arcs[0][0] > arcs[-1][1]:
            skipped_wrapped += 1
            continue

        pool = donors_by_gene.get(gene) or []
        if not pool:
            no_donor += 1
            continue

        lo = max(0, arcs[0][0] - PAD)
        hi = min(glen, arcs[-1][1] + PAD)
        if hi - lo < MIN_SPLICED:
            continue

        window = g[lo:hi]
        placed = _placements(window, _sample(pool, N_DONORS))
        v = _settle_junction(_vote(placed), placed, window, f.strand, gene)
        if v is None:
            no_vote += 1
            continue

        new = [(s + lo, e + lo) for s, e in v]
        if new == arcs:
            continue

        old = (f.start, f.end, list(arcs))
        f.exons = new
        f.start = new[0][0]
        f.end = new[-1][1]
        f.notes.append("geometry_source=glocal-exon-vote")
        f.notes.append("geometry_was=%d-%d exons=%s"
                       % (old[0], old[1],
                          ",".join("%d-%d" % (s, e) for s, e in old[2])))
        moved += 1

    if seen:
        parts = ["%d/%d intron-bearing tRNA re-placed" % (moved, seen)]
        if skipped_wrapped:
            parts.append("%d crossed the origin and were left alone" % skipped_wrapped)
        if no_donor:
            parts.append("%d had no donor" % no_donor)
        if no_vote:
            parts.append("%d had no plausible exon pair" % no_vote)
        diag.append("; ".join(parts))
    return moved


MIN_FIT = 1.6           # score per base, of 2.0, of the donors that place a recovered pair
SURE_FIT = 1.9          # from here the ends of the intron are not asked for
_INTRON_ENDS = re.compile("GTG[CT]G.*A[CT]$", re.S)


def _fitting_pair(view, donors, max_intron):
    """The exon pair the donors agree on in `view`, read 5' to 3'.

    Returns (donors that fit, mean fit of the voters, pair) when the pair passes, else None:
    the donors fit nearly base for base, or they fit well and the intron has the ends of a
    group II intron.
    """
    placed = []
    for _acc, a, b in donors:
        r = _pair_on_strand(view, a, b, max_intron)
        if r:
            placed.append((r[0] / float(len(a) + len(b)), r[1], r[2]))
    pair = _vote(placed)
    if pair is None:
        return None
    voters = _voters(placed)
    fit = sum(p[0] for p in voters) / len(voters)
    if fit >= SURE_FIT or fit >= MIN_FIT and _INTRON_ENDS.match(view[pair[0][1]:pair[1][0]]):
        return sum(p[0] >= MIN_FIT for p in placed), fit, pair
    return None


def recover_exon_pair(annotations, genome_seq, exon_db, glen, diagnostics=None):
    """Find both exons of an intron-bearing tRNA that was called as one piece.

    One record of the reference sets holds the reverse complement of trnG-UCC. Exon 2 matched
    it best in some genomes, which gave a call of one piece on the wrong strand, and the pair
    itself was lost. Donor exons are placed on both strands around such a call; the pair is
    taken when the donors fit well and the intron has the ends of a group II intron (GTGYG...AY),
    or when they fit nearly base for base (GTGAG, for one, is the donor in Crassulaceae). A call
    that a pair of the same gene already covers is dropped.

    trnG-GCC has no intron in seed plants and is not touched. Returns (recovered, dropped).
    """
    g = str(genome_seq).upper()
    donors_by_gene = load_donors(exon_db)
    of = lambda f: canonical_gene(f.gene_name) if f.gene_type == "tRNA" else None
    arcs = lambda f: list(f.exons or _coords.region_arcs(f.start, f.end, glen))
    single = lambda f: _coords.biological_exon_count(arcs(f), glen) == 1
    recovered, dropped = 0, []
    for f in list(annotations):
        gene = of(f)
        if gene is None or gene == "trnG-GCC" or not single(f) or not donors_by_gene.get(gene):
            continue
        reach = _max_intron(gene)
        if _coords.region_length(f.start, f.end, glen) + 2 * reach >= glen:
            continue
        win = _coords.open_window(g, f.start, f.end, glen, buffer=reach)
        # The strand is the one most donors fit, not the one with the best mean: a few records
        # of the reference sets hold the reverse complement, and three of those fitting base
        # for base once outscored 38 correct ones, which wrote trnG-UCC on the wrong strand.
        best, n = None, len(win.seq)
        for strand in (1, -1):
            got = _fitting_pair(win.seq if strand == 1 else _rc(win.seq),
                                _sample(donors_by_gene[gene], N_DONORS), reach)
            if got and (best is None or got[:2] > best[0]):
                (s1, t1), (s2, t2) = got[2]
                best = (got[:2], strand, got[2] if strand == 1
                        else [(n - t2, n - s2), (n - t1, n - s1)])
        if best is None:
            continue
        ivs = [win.interval(a, b) for a, b in best[2]]
        if any(a > b for a, b in ivs) or ivs[0][0] > ivs[1][0]:      # an exon or the gene
            continue                                                 # crosses the origin
        if not any(min(b, e) > max(a, s) for a, b in ivs for s, e in arcs(f)):
            continue                                                 # another copy, not this call
        if any(o is not f and of(o) == gene and not single(o)
               and any(min(b, e) > max(a, s) for a, b in ivs for s, e in arcs(o))
               for o in annotations):
            dropped.append(f)
            annotations.remove(f)
            continue
        f.notes.append("both exons recovered; was one piece %d-%d(%s)"
                       % (f.start, f.end, "+" if f.strand == 1 else "-"))
        f.exons, f.strand, f.has_intron = ivs, best[1], True
        f.start, f.end = ivs[0][0], ivs[1][1]
        recovered += 1
    if diagnostics is not None and (recovered or dropped):
        diagnostics.append("%d intron-bearing tRNA called as one piece now have both exons; "
                           "%d duplicate call(s) dropped" % (recovered, len(dropped)))
    return recovered, dropped


FALSE_FIT = 1.3         # score per base, of 2.0, that the best donor reaches at any true locus


def drop_false_pairs(trnas, genome_seq, exon_db, glen):
    """Drop the calls with an intron that no known exon pair fits.

    ARAGORN is asked for introns and reports some in chance matches: trnS-UGA, trnD-GUC or
    trnM-CAU with an "intron", in seed plants mostly inside ndhF. Only the genes of
    INTRON_TRNA_GENES have an intron in a plastome, so at a true locus the exons of one of
    them can be placed. The name is not asked for: ARAGORN misreads some anticodons.
    Must run before the sources are merged, where a call with an intron outranks the others.
    """
    donors_by_gene = load_donors(exon_db)
    if not donors_by_gene:
        return list(trnas), []
    g = str(genome_seq).upper()
    kept, dropped = [], []
    for f in trnas:
        arcs = sorted(f.exons) if getattr(f, "exons", None) else []
        if (_coords.biological_exon_count(arcs, glen) < 2
                or _coords.region_length(f.start, f.end, glen) + 2 * PAD >= glen):
            kept.append(f)
            continue
        window = _coords.open_window(g, f.start, f.end, glen, buffer=PAD).seq
        own = canonical_gene(f.gene_name)
        genes = sorted(donors_by_gene, key=lambda x: (x != own, x))
        # one donor at a time: the first that fits settles it, usually the very first
        fits = any(p[0] >= FALSE_FIT for gene in genes
                   for donor in _sample(donors_by_gene[gene], N_DONORS)
                   for p in _placements(window, [donor]))
        (kept if fits else dropped).append(f)
    return kept, dropped


SEED = 12               # bases of a donor exon that must be found exactly


def _seed_sites(view, exons):
    """[(first, last position, seeds)] of the places where the exons share SEED bases with `view`."""
    count = Counter(k for e in exons for k in {e[i:i + SEED] for i in range(len(e) - SEED + 1)})
    seeds = {k for k, n in count.items() if n > 1 or len(exons) < 20}
    sites = []
    for i in range(len(view) - SEED + 1):
        if view[i:i + SEED] in seeds:
            if sites and i - sites[-1][1] <= SEED:
                sites[-1][1], sites[-1][2] = i, sites[-1][2] + 1
            else:
                sites.append([i, i, 1])
    return sites


def find_lost_pairs(trnas, genome_seq, exon_db, glen):
    """Intron-bearing tRNAs that no caller reported, found from the donor exons.

    trnK-UUU was missed in 15 of 697 genomes although both exons were intact: ARAGORN gives up
    on an intron of about 3 kb, and the BLAST search of the exon database returns its first 500
    subjects only, none of them trnK. Runs for a gene that is absent altogether, so it can add
    a gene but not touch one. Returns new features.
    """
    donors_by_gene = load_donors(exon_db)
    g = str(genome_seq).upper()
    present = {canonical_gene(f.gene_name) for f in trnas}
    taken = [(iv, f.strand) for f in trnas for iv in (f.exons or [(f.start, f.end)])]
    found = []
    for gene in sorted(donors_by_gene):
        if gene in present or gene == "trnG-GCC":            # no intron in seed plants
            continue
        pool, reach, cands = donors_by_gene[gene], _max_intron(gene), []
        for strand in (1, -1):
            view = g if strand == 1 else _rc(g)
            second = _seed_sites(view, [b for _acc, _a, b in pool])
            for a in _seed_sites(view, [a for _acc, a, _b in pool]):
                cands += [(a[2] + b[2], strand, a[0], b[1]) for b in second
                          if MIN_INTRON <= b[0] - a[1] <= reach + 60]
        cands.sort(key=lambda c: (-c[0], c[1], c[2]))
        hits = []
        for _n, strand, lo, hi in cands[:6]:
            view = g if strand == 1 else _rc(g)
            lo = max(0, lo - 60)
            got = _fitting_pair(view[lo:hi + SEED + 60], _sample(pool, N_DONORS), reach)
            if got is None:
                continue
            ivs = [(a + lo, b + lo) for a, b in got[2]]
            if strand == -1:
                ivs = [(glen - b, glen - a) for a, b in reversed(ivs)]
            if not any(st == strand and min(b, e) > max(a, s)
                       for a, b in ivs for (s, e), st in taken):
                hits.append((got[:2], strand, ivs))
        hits.sort(key=lambda h: (-h[0][0], -h[0][1], h[2]))
        both = gene in ("trnA-UGC", "trnI-GAU")              # one copy in each repeat
        for (_n, fit), strand, ivs in hits:
            mine = [f for f in found if f.gene_name == gene]
            if mine and (not both or len(mine) > 1 or mine[0].strand == strand):
                continue
            found.append(Feature(
                gene_name=gene, gene_type="tRNA", start=ivs[0][0], end=ivs[1][1], strand=strand,
                exons=ivs, has_intron=True, engine="B", s_model=round(fit / 2, 3),
                notes=["both exons found with the exon database; no caller reported this gene"]))
    return found
