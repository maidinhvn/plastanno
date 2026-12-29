"""
Engine A: Reference-based annotation using Exonerate.

Key improvements over v1:
- Pre-built protein DB (not on-the-fly from relatives)
- Search BOTH IRs for IR genes
- Returns Feature objects with s_ref score
"""
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import List, Dict

from ..core.feature import Feature
from ..core import coords as _coords
from .external import ToolError, run_tool
from ..core import ambiguity as _ambiguity


# Exonerate executable, resolved in order: $PLASTANNO_EXONERATE override, then the
# `exonerate` found on PATH, then a last-resort default. Keeps the tool portable
# while still working out-of-the-box where exonerate is already on PATH.
EXONERATE = (os.environ.get("PLASTANNO_EXONERATE")
             or shutil.which("exonerate")
             or "exonerate")            # fails naming the binary, not a stranger's path
BUFFER    = 2000   # bp buffer around search region

# IR genes need to be searched in both IRb and IRa
# One definition, owned by core.ir_genes. The name is kept so existing imports
# and the CLAUDE.md reference still resolve; the contents are unchanged.
from ..core.ir_genes import IR_DUPLICATED_GENES as IR_GENES

RRNA_PRODUCTS = {
    "rrn16" : "16S ribosomal RNA",
    "rrn23" : "23S ribosomal RNA",
    "rrn4.5": "4.5S ribosomal RNA",
    "rrn5"  : "5S ribosomal RNA",
}

# Minimum gap (bp) between two physical copies of an rRNA gene when separating the
# IR copies by spatial clustering in detect_rrna. Larger than the longest rRNA gene
# (rrn23 ≈ 2.9 kb) so a single copy is never split, yet far below the inverted-repeat
# copy separation (≥10 kb) so the two copies are never merged.
_COPY_GAP = 4000


def get_search_regions(gene_name, ir_boundaries, genome_len):
    """
    Return list of (start, end) regions to search.
    IR genes: search both IRb and IRa.
    Others  : search their expected region only.
    """
    def region_coords(region):
        coords = ir_boundaries.get(region)
        if not coords: return None
        # The buffer is applied on the circle. Clamping it to the ends of the
        # sequence removed exactly the room the aligner needed at the origin.
        s, e = coords
        return (s - BUFFER) % genome_len, (e + BUFFER) % genome_len

    if gene_name in IR_GENES:
        regions = []
        for r in ["IRb", "IRa"]:
            c = region_coords(r)
            if c: regions.append(c)
        return regions if regions else [(0, genome_len)]

    # Determine region from gene catalog (passed via genome_len hack)
    # Default: search full genome (safe fallback)
    return [(0, genome_len)]


def run_exonerate_region(genome_seq, protein_seq,
                          gene_name, prot_acc,
                          region_start, region_end, genome_len=None):
    """Run Exonerate on a genomic region, read forward around the circle.

    The region used to be cut out with `genome_seq[max(0, s - BUFFER):
    min(L, e + BUFFER)]`. Two things went wrong with that. A region that crosses
    the origin has start > end, so the slice is EMPTY and every gene in it — clpP
    and ycf3 in a genome whose LSC wraps — is never searched for. And near either
    end of the sequence the buffer was clamped away rather than continued from the
    other side, so a gene at the boundary lost the flank the aligner needed and
    came back 250-500 bp short.
    """
    window = _coords.open_window(genome_seq, region_start, region_end,
                                 genome_len or len(genome_seq), buffer=BUFFER)
    region = window.seq

    with tempfile.TemporaryDirectory() as tmpdir:
        genome_fa  = os.path.join(tmpdir, "region.fasta")
        protein_fa = os.path.join(tmpdir, "protein.fasta")

        with open(genome_fa,  "w") as f:
            f.write(f">region\n{region}\n")
        with open(protein_fa, "w") as f:
            f.write(f">{prot_acc}\n{protein_seq}\n")

        cmd = [
            EXONERATE,
            "--model",          "protein2genome",
            "--query",          protein_fa,
            "--target",         genome_fa,
            "--score",          "30",
            "--percent",        "20",
            "--bestn",          "2",
            "--showalignment",  "no",
            "--showvulgar",     "no",
            "--showtargetgff",  "yes",
            "--softmasktarget", "no",
        ]
        try:
            result = run_tool(cmd, timeout=600)
        except subprocess.TimeoutExpired:
            raise ToolError("exonerate did not finish %s within 600 s" % gene_name) from None

        hits = _parse_exonerate_gff(
            result.stdout, gene_name, prot_acc, window
        )
    return hits


def _parse_exonerate_gff(gff_text, gene_name, prot_acc, window):
    """
    Parse an Exonerate protein2genome target-GFF block into Feature objects.

    Exonerate emits, per alignment: one 'gene' line (outer bounds + identity/
    similarity) followed by one 'cds' (and 'exon') line per coding segment, with
    'intron' lines between them. The previous version read only the 'gene' line,
    so multi-exon genes were flattened into a single span that included introns.
    This version collects every coding segment into Feature.exons (0-based,
    half-open, genome coordinates, ascending) so spliced genes are correct.

    The 'exon' line's attributes also report how many insertions/deletions the
    alignment had to introduce. protein2genome models frameshifts, so a non-zero
    count means the aligned extent is NOT a whole number of codons: the segment
    length is not a multiple of 3, the reading frame breaks, and downstream
    translation picks up spurious internal stops. That information was previously
    discarded, and such an alignment was written out as if it were a clean coding
    sequence. We now carry it on the Feature (`frameshifts`) so selection can
    prefer a frame-clean candidate for the same locus.
    """
    hits = []
    cur = None

    def finalize(h):
        if h is None:
            return
        # Coordinates are still local to the window here; the window maps them onto
        # the genome, splitting anything that lands across the origin into two arcs
        # and giving the feature the start > end that says so.
        local = sorted(h["cds"] or h["exon"] or [(h["gstart"], h["gend"])])
        exons = sorted(a for ls, le in local for a in window.arcs(ls, le))
        gs = window.to_genomic(local[0][0])
        ge = window.interval(local[-1][0], local[-1][1])[1]
        feat = Feature(
            gene_name=gene_name, gene_type="CDS",
            start=gs, end=ge, strand=h["strand"],
            engine="A", s_ref=h["sim"],
        )
        feat.exons = exons
        feat.has_intron = len(exons) > 1
        feat.frameshifts = h["indels"]
        if h["indels"]:
            feat.notes.append(
                "Exonerate alignment contains %d frameshift indel(s)" % h["indels"])
        hits.append(((-h["score"], h["gstart"], h["gend"], h["strand"]), feat))

    for line in gff_text.split("\n"):
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        ftype = parts[2].lower()
        if ftype not in ("gene", "cds", "exon"):
            continue
        start = int(parts[3]) - 1          # local to the window; mapped in finalize
        end   = int(parts[4])
        strand = 1 if parts[6] == "+" else -1

        if ftype == "gene":
            finalize(cur)
            sim = 0.0
            for attr in parts[8].split(";"):
                if "similarity" in attr.lower():
                    try:
                        sim = float(attr.split()[-1]) / 100
                    except Exception:
                        pass
            cur = {"gstart": start, "gend": end, "strand": strand, "sim": sim,
                   "cds": [], "exon": [], "indels": 0, "score": _number(parts[5])}
        elif cur is not None:
            cur[ftype].append((start, end))
            if ftype == "exon":
                # "insertions 0 ; deletions 1 ; identity ..." — a non-zero count is
                # a frameshift Exonerate had to model to keep the alignment going.
                for attr in parts[8].split(";"):
                    a = attr.strip().lower()
                    if a.startswith(("insertions", "deletions")):
                        try:
                            cur["indels"] += int(a.split()[-1])
                        except Exception:
                            pass

    finalize(cur)
    # Exonerate gives alignments of equal score in an order that changes from run to run (6 of 120
    # runs on two identical copies of the rps12 3' exons, NC_061347.1), and what is chosen among
    # equals depends on the order. Score first, as Exonerate means it, then the place.
    return [f for _, f in sorted(hits, key=lambda x: x[0])]


def _number(text):
    try:
        return float(text)
    except ValueError:
        return 0.0


_WHOLE_HIT = 0.6   # of the usual coding length: the length filter of core.reconcile._select


def run_exonerate_gene(genome_seq, gene_name,
                        protein_db, ir_boundaries,
                        gene_catalog, threads=4, ref_proteins=None,
                        relatives=None):
    """
    Run Exonerate for one gene using pre-built protein DB.
    If ref_proteins supplies a protein for this gene (from a user-provided
    --reference), it is tried first and the built-in DB proteins act as a
    fallback — so a closer reference is used when available without ever losing
    the default coverage.
    Returns list of Feature objects.
    """
    from Bio import SeqIO
    # Built-in per-gene protein DB (fallback / default)
    prot_fasta = Path(protein_db) / f"{gene_name}.fasta"
    proteins = []
    if prot_fasta.exists():
        try:
            proteins = list(SeqIO.parse(str(prot_fasta), "fasta"))
        except Exception:
            proteins = []

    # Try the query's closest relatives first.
    #
    # Step 3 BLASTs the genome against genus_reps and hands the ranked result to
    # run_engine_a, which used to discard it: `relatives` appeared twice in this
    # file, in a comment and in a signature, and never in a body. Every genome was
    # therefore annotated against the same five references -- whichever five came
    # first in the FASTA -- two angiosperms, a fern and two algae.
    #
    # NC_037507.1 is the demonstration. Its top relative is NC_001319, which IS in
    # this database and whose atpA is 99.6% identical over 507/507 residues, and
    # Engine A never tried it because it is not in the first five lines.
    #
    # Only the ORDER changes: no protein is added or removed, and the [:5] cap
    # below is untouched. A genome with no relative in the database keeps exactly
    # the order it had.
    if relatives:
        rank = {}
        for i, r in enumerate(relatives):
            acc = str(r.get("accession", "")).split(".")[0]
            if acc:
                rank.setdefault(acc, i)

        def _key(idx_prot):
            i, p = idx_prot
            src = p.id.rsplit("_" + gene_name, 1)[0].split(".")[0]
            return (rank.get(src, len(relatives)), i)   # i keeps file order stable

        proteins = [p for _, p in sorted(enumerate(proteins), key=_key)]

    # Overlay user-reference protein(s) first (auto fallback to DB below)
    # under this name or the one GenBank uses for it (pbf1 is psbN there)
    from ..annotate.special_cases import SYNONYMS
    for name in dict.fromkeys((SYNONYMS.get(gene_name, gene_name), gene_name)):
        proteins = list((ref_proteins or {}).get(name, [])) + proteins

    if not proteins:
        return []

    genome_len = len(genome_seq)
    cat        = gene_catalog.get(gene_name, {})
    exp        = cat.get("expected_len")

    # Five references are used. One cut short in its own record (a fern's rpoB that ends at the
    # first codon RNA editing repairs, 42 aa) can only find a fragment: it is tried in its turn
    # but does not count as one of the five. Leaving it out lost the short ycf1 of a moss.
    chosen, whole = [], 0
    for p in proteins:
        if whole == 5:
            break
        chosen.append(p)
        whole += not (exp and 3 * len(p.seq) < _WHOLE_HIT * exp)

    # Get search regions
    region_key = cat.get("region", "LSC")

    if gene_name in IR_GENES or region_key in ("IRb","IR"):
        search_regs = []
        for r in ["IRb","IRa"]:
            c = ir_boundaries.get(r)
            if c: search_regs.append(c)
        if not search_regs:                       # IR-lacking: search whole genome
            search_regs = [(0, genome_len)]
    else:
        c = ir_boundaries.get(region_key)
        search_regs = [c] if c else [(0, genome_len)]

    def search(regions):
        found = []
        for reg_s, reg_e in regions:
            for prot in chosen:
                found.extend(run_exonerate_region(
                    genome_seq  = genome_seq,
                    protein_seq = str(prot.seq),
                    gene_name   = gene_name,
                    prot_acc    = prot.id,
                    region_start= reg_s,
                    region_end  = reg_e,
                    genome_len  = genome_len,
                ))
        return found

    # Run Exonerate on each region
    all_hits = search(search_regs)

    # An inverted repeat that has expanded over the single-copy region takes that region's genes
    # with it, in two copies. A gene searched only in its catalog region is then never found:
    # ndhA, the one SSC gene with an intron, was lost whole in genomes whose SSC had shrunk to a
    # few kb (Engine B's profile hits cover one exon each, below the length filter). When the
    # catalog region gives no hit that could pass that filter, the gene is looked for in both IR
    # copies. "No hit at all" was not enough: the 2 kb window around the SSC reaches a fragment of
    # an IR copy sitting near the boundary (Cyperaceae ndhA), and that fragment is then dropped.
    # What the IR search finds is marked for review. The note does not claim the gene lies outside
    # its catalog region: ycf1 straddling SSC/IRa is found this way too.
    from ..core.finalize import IR_SEARCH
    in_ir = gene_name in IR_GENES or region_key in ("IRb", "IR")
    irs = [ir_boundaries.get(r) for r in ("IRb", "IRa") if ir_boundaries.get(r)]
    passes = lambda h: not exp or _coords.spliced_length(h, genome_len) >= _WHOLE_HIT * exp
    if not any(passes(h) for h in all_hits) and not in_ir and ir_boundaries.get(region_key) \
            and len(irs) == 2:
        ir_hits = search(irs)
        for h in ir_hits:
            h.notes.append(IR_SEARCH + "found by searching the inverted repeats, because its "
                           "catalog region (%s) gave no complete hit" % region_key)
        all_hits = [h for h in all_hits
                    if not any(_coords.overlap_bp(h, k, genome_len) > 0 for k in ir_hits)] + ir_hits

    # And the other way round: a gene of the repeat may lie in a single copy. ndhB does in
    # Rhododendron, and it was never found there, whole and intact as it is. Whatever is still
    # missing is looked for in the regions not searched yet; only a complete gene counts.
    if exp and not any(passes(h) for h in all_hits) and len(irs) == 2:
        searched = search_regs + ([] if in_ir else irs)
        rest = [r for r in ir_boundaries.values() if r and r not in searched]
        far = [h for h in search(rest) if passes(h)]
        for h in far:
            h.notes.append(IR_SEARCH + "found by searching the whole genome, because its usual "
                           "region (%s) gave no complete hit" % region_key)
        all_hits += far

    # Deduplicate by actual overlap, not by a 500-bp bucket of the start
    # coordinate: two hits 2 bp apart either side of a bucket edge both survived,
    # and two genuine copies inside one bucket were collapsed into one.
    #
    # An alignment of the whole gene comes before a fragment, whatever their identities. Sorted by
    # identity alone, 126 bp at 100% threw out the 3.2 kb rpoB at 71% that they lie in, and the
    # length filter then dropped the fragment: rpoB was absent from 13 of 29 ferns.
    deduped = []
    for hit in sorted(all_hits, key=lambda h: (not passes(h), -h.s_ref)):
        if not any(_coords.locus_overlap_fraction(k, hit, genome_len) > 0
                   for k in deduped):
            deduped.append(hit)
    return deduped


def _one_gene(c, h):
    """Is this alignment the next part of the gene in cluster c? It is near, and the two together
    are not much longer than the reference. Without the second test an rrn5 of 121 bp took in a
    chance match 100 bp away and came out at 273 bp (Kolkwitzia amabilis NC_029874.1)."""
    return h["qs"] <= c["qe"] + 200 and max(c["qe"], h["qe"]) - c["qs"] <= 1.5 * h["slen"]


def _rrna_rank(c):
    """Ordering for rRNA alignment clusters, on keys that survive the transform.

    Score, then how much evidence backs it, then the reference's own name. Query
    coordinates are deliberately NOT here: they are exactly what a rotation or a
    reverse complement changes, so ordering by them is deterministic within one
    presentation of a genome and arbitrary between two. An earlier version had
    -qs and qe ahead of the subject id; the rrn16 case that prompted this was
    separated one key earlier, by len_sum, so it happened not to show — a tie at
    equal score AND equal length would still have flipped.

    If bitscore, aligned length and subject all tie, the two clusters come from the
    same reference with the same evidence and either is the same answer.
    """
    return (c["bitscore"], c["len_sum"], c.get("sid", ""))


# Reference entries (name, length) that are not used. In both records one copy of the inverted
# repeat has the 23S gene beginning about 155 bp too early, the other copy has it right (2,810
# bp). No other of the 3,000 references begins there. Longer alignments score higher, so these
# two set the start in Primulaceae and Actinidiaceae.
RRNA_WRONG_REFERENCES = {("NC_034678.1_rrn23", 2969), ("NC_034915.1_rrn23", 2968)}


# First and last 20 bases of two tobacco rRNA genes (NC_001879.2).
RRNA_ENDS = {
    "rrn16" : ("TCTCATGGAGAGTTCGATCC", "GCGGCTGGATCACCTCCTTT"),
    "rrn4.5": ("GAAGGTCACGGCGAGACGAG", "ACAGACCGGTAGACTTGAAC"),
}
RRNA_END_SHIFT = 12               # bases an end may move
RRNA_END_MISMATCH = 4             # of 20


def anchor_rrna_ends(feature, genome_seq):
    """Put the ends of rrn16 and rrn4.5 where the conserved first and last bases are.

    A call takes the ends of the one reference that aligns best, and the references do not
    agree: the same rrn16 came out starting at TCTCATGG in one genome and one base earlier in
    the next. The ends themselves are conserved, so they are looked for within a few bases of
    the call. An end without a good match stays. rrn23 and rrn5 are left as they are: there it
    did not help, and outside the flowering plants it did harm (parked/release_3.2.0/).
    Returns the shifts (5', 3') in the direction of transcription.
    """
    ends = RRNA_ENDS.get(feature.gene_name)
    if not ends:
        return 0, 0
    glen, pad = len(genome_seq), RRNA_END_SHIFT + 20
    win = _coords.open_window(genome_seq, feature.start, feature.end, glen, buffer=pad)
    n, plus = len(win.seq), feature.strand == 1
    if n >= glen or n <= 2 * pad:
        return 0, 0
    seq = win.seq.upper() if plus else _revcomp(win.seq.upper())

    def nearest(anchor, at):              # at: where the anchor would begin now
        best = None
        for d in range(-RRNA_END_SHIFT, RRNA_END_SHIFT + 1):
            miss = sum(a != b for a, b in zip(seq[at + d:at + d + 20], anchor))
            if miss <= RRNA_END_MISMATCH and (best is None or (miss, abs(d)) < best[0]):
                best = ((miss, abs(d)), d)
        return best[1] if best else 0

    five, three = nearest(ends[0], pad), nearest(ends[1], n - pad - 20)
    if five or three:
        a, b = pad + five, n - pad + three
        feature.start, feature.end = win.interval(a, b) if plus else win.interval(n - b, n - a)
        feature.notes.append("rRNA ends set on the conserved terminal bases (%+d, %+d)" % (five, three))
    return five, three


def _revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def detect_rrna(genome_seq, rrna_dbs, threads=4):
    """Detect rRNA genes using BLAST full-length databases.

    BLAST returns each rRNA copy as one or several HSPs (a long gene is split
    wherever local mismatches break the alignment). The previous version kept a
    single best-pident HSP per 25 kb bin, which had two failure modes: (a) when
    the best HSP covered only part of the gene the feature was truncated (e.g.
    rrn16 reported as 67 bp), and (b) a short spurious opposite-strand HSP could
    out-score the real alignment and flip the strand. Both share one root cause —
    picking one HSP instead of the full-length alignment.

    This version, per 25 kb bin (≈ one IR copy), chooses the dominant strand by
    total bitscore (the real full-length alignment outweighs a short spurious
    hit), then clusters the co-linear HSPs on that strand (rRNA has no introns,
    so the gene is one contiguous block) and reports the highest-scoring cluster
    spanning min start → max end. Boundaries and strand therefore both reflect
    the real alignment.
    """
    import tempfile, os
    from collections import defaultdict

    features = []
    with tempfile.NamedTemporaryFile(
        suffix=".fasta", mode="w", delete=False
    ) as f:
        f.write(f">query\n{genome_seq}\n")
        qfa = f.name

    try:
        for gene, db in rrna_dbs.items():
            if not Path(db + ".nhr").exists(): continue

            r = run_tool([
                "blastn", "-query", qfa, "-db", db,
                "-outfmt",
                "6 sseqid qstart qend sstrand pident length bitscore slen",
                "-max_target_seqs", "50",
                "-perc_identity",   "80",
                "-num_threads",     str(threads),
            ])

            # Separate the (usually two IR) copies of this gene by SPATIAL
            # clustering rather than a fixed 25 kb bin. A fixed bin merged the two
            # copies whenever the SSC was small — e.g. the operon-terminal rrn5 /
            # rrn4.5 copies can sit only ~15 kb apart, so both fell in one 25 kb
            # bin and the pipeline emitted a single copy (the other became a false
            # negative). Single-linkage with a gap of _COPY_GAP separates physical
            # copies (IR copies are ≥10 kb apart) without splitting one gene (all
            # of a gene's HSPs lie within its ≤3 kb span, far below _COPY_GAP).
            raw = []
            for line in r.stdout.strip().split("\n"):
                p = line.split("\t")
                if len(p) < 8 or (p[0], int(p[7])) in RRNA_WRONG_REFERENCES: continue
                length = int(p[5])
                if length < 50: continue
                raw.append({
                    "sid":p[0], "qs":int(p[1]) - 1, "qe":int(p[2]),
                    "strand":1 if p[3]=="plus" else -1,
                    "pident":float(p[4]), "length":length, "bitscore":float(p[6]), "slen":int(p[7]),
                })

            raw.sort(key=lambda h: h["qs"])
            copies = []
            for h in raw:
                if copies and h["qs"] - copies[-1]["_end"] <= _COPY_GAP:
                    copies[-1]["hsps"].append(h)
                    copies[-1]["_end"] = max(copies[-1]["_end"], h["qe"])
                else:
                    copies.append({"hsps":[h], "_end":h["qe"]})

            for copy in copies:
                hsps = copy["hsps"]
                # Reconstruct each DB subject's view of this copy: a single good
                # reference covers the whole gene, but its alignment may be split
                # into several HSPs by local mismatches. Merge each subject's
                # co-linear HSPs (same strand, ≤200 bp gap) into one span; do NOT
                # merge across subjects (their differing lengths would inflate the
                # boundaries). Then keep the highest-scoring subject — full-length
                # (merged within subject) yet tight (one reference's boundaries).
                by_sid = defaultdict(list)
                for h in hsps:
                    by_sid[h["sid"]].append(h)

                candidates = []
                for sub_hsps in by_sid.values():
                    # dominant strand for this subject, then cluster co-linear HSPs
                    by_strand = defaultdict(float)
                    for h in sub_hsps:
                        by_strand[h["strand"]] += h["bitscore"]
                    sstrand = max(by_strand, key=by_strand.get)
                    same = sorted((h for h in sub_hsps if h["strand"] == sstrand),
                                  key=lambda h: h["qs"])
                    clusters = []
                    for h in same:
                        if clusters and _one_gene(clusters[-1], h):
                            c = clusters[-1]
                            c["qe"]          = max(c["qe"], h["qe"])
                            c["bitscore"]   += h["bitscore"]
                            c["pident_sum"] += h["pident"] * h["length"]
                            c["len_sum"]    += h["length"]
                        else:
                            clusters.append({
                                "qs":h["qs"], "qe":h["qe"], "bitscore":h["bitscore"],
                                "pident_sum":h["pident"]*h["length"], "len_sum":h["length"],
                                "strand":sstrand, "sid":sub_hsps[0]["sid"],
                            })
                    candidates.append(max(clusters, key=_rrna_rank))

                # The strand most references have. In 85 of the 12,000 entries the gene was
                # annotated, and so extracted, on the wrong strand; one of them set the strand
                # of rrn16 and rrn23 in NC_039998.1.
                plus = sum(c["strand"] == 1 for c in candidates)
                if 2 * plus != len(candidates):
                    candidates = [c for c in candidates
                                  if (c["strand"] == 1) == (2 * plus > len(candidates))]

                # Ties are common here and must not be broken by iteration order.
                # Two reference subjects scoring exactly 5486.0 on the same rrn16
                # copy, whose spans differ by ONE base, were separated only by which
                # HSP BLAST happened to report first — and that order reverses when
                # the genome is reverse-complemented.
                #
                # The shared policy applies: rank on the alignment evidence alone,
                # collapse clusters that describe the same span, and if several
                # distinct spans still rank equally, report one as a stable
                # representative and record the rest.
                best, _alts, _amb, _ord = _ambiguity.resolve(
                    candidates,
                    evidence=lambda c: (c["bitscore"], c["len_sum"]),
                    digest=lambda c: c.get("sid", ""),
                    model=lambda c: (c["qs"], c["qe"], c["strand"]))
                pident = best["pident_sum"] / best["len_sum"]
                _f = Feature(
                    gene_name = gene,
                    gene_type = "rRNA",
                    product   = RRNA_PRODUCTS.get(gene, gene),
                    start     = best["qs"],
                    end       = best["qe"],
                    strand    = best["strand"],
                    engine    = "A",
                    s_ref     = pident / 100,
                )
                if _amb:
                    _f.ambiguity_id = _amb
                    _f.flag = "NEEDS_REVIEW"
                    for _a in _alts:
                        _f.alternatives.append({
                            "caller": "BLAST", "gene_name": gene, "type": "rRNA",
                            "strand": _a["strand"], "start": _a["qs"],
                            "end": _a["qe"], "exons": [(_a["qs"], _a["qe"])],
                            "wrapped": _a["qs"] > _a["qe"],
                            "score": round(_a["bitscore"], 1),
                            "distance_bp": abs(_a["qs"] - best["qs"]),
                            "ambiguity_id": _amb,
                        })
                    _f.notes.append(
                        "%d reference alignments rank equally here (%s); one span "
                        "is reported and the rest recorded"
                        % (len(_alts) + 1, _amb))
                anchor_rrna_ends(_f, genome_seq)
                features.append(_f)
    finally:
        os.unlink(qfa)

    return settle_rrna_copies(features, len(genome_seq))


_RRNA_FRAGMENT = 0.2      # of the longest copy in the genome
_ORIGIN_SLACK = 10        # bp an alignment may stop short of the end of the sequence


def settle_rrna_copies(features, genome_len):
    """Join an rRNA gene cut by the origin; drop the fragments beside complete copies.

    BLAST reads the genome as a line, so a gene across position 1 comes back as two pieces.
    And a stretch of 50 to 200 bp of rrn16 or rrn23 elsewhere in the genome was written as a
    gene: 24 such calls on 838 development genomes, none of them an rRNA in GenBank.
    """
    out = []
    for gene in dict.fromkeys(f.gene_name for f in features):
        copies = [f for f in features if f.gene_name == gene]
        head = next((f for f in copies if f.start <= _ORIGIN_SLACK), None)
        tail = next((f for f in copies if f is not head and head is not None
                     and f.strand == head.strand and f.end >= genome_len - _ORIGIN_SLACK), None)
        if tail is not None:
            tail.exons = [(0, head.end), (tail.start, genome_len)]
            tail.end = head.end
            tail.s_ref = min(tail.s_ref, head.s_ref)
            tail.notes.append("one gene across position 1; the two parts were joined")
            copies.remove(head)
        size = {id(f): sum(e - s for s, e in f.exons) if f.exons else f.end - f.start
                for f in copies}
        out += [f for f in copies if size[id(f)] >= _RRNA_FRAGMENT * max(size.values())]
    return out


def load_reference_proteins(ref_path):
    """Extract per-gene protein sequences from an annotated reference GenBank, for
    overlaying onto the built-in protein DB (the --reference option). Returns
    {gene_name: [SeqRecord, ...]}; empty dict if the file cannot be read as
    GenBank (e.g. a plain FASTA carries no gene annotations to extract)."""
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    out = {}
    try:
        recs = list(SeqIO.parse(ref_path, "genbank"))
    except Exception:
        recs = []
    for rec in recs:
        for f in rec.features:
            if f.type != "CDS":
                continue
            g = (f.qualifiers.get("gene", [None])[0]
                 or f.qualifiers.get("product", [None])[0])
            if not g:
                continue
            tr = (f.qualifiers.get("translation", [None])[0])
            if not tr:
                try:
                    s = str(f.extract(rec.seq))
                    tr = str(Seq(s[: len(s)//3*3]).translate(table=11)).rstrip("*")
                except Exception:
                    continue
            if tr:
                out.setdefault(g, []).append(SeqRecord(Seq(tr), id=f"ref_{g}", description=""))
    return out


def run_engine_a(
    genome_seq,
    ir_boundaries,
    relatives,
    protein_db,
    gene_catalog,
    threads = 4,
    ref_proteins = None,
) -> List[Feature]:
    """
    Run Engine A: reference-based annotation.
    1. CDS via Exonerate (pre-built protein DB, optionally overlaid by ref_proteins)
    2. rRNA via BLAST (full-length DB)
    """
    features = []

    # 1. CDS annotation
    from pathlib import Path
    prot_dir = Path(protein_db)
    genes = [p.stem for p in sorted(prot_dir.glob("*.fasta"))]

    def one(gene_name):
        return run_exonerate_gene(
            genome_seq   = genome_seq,
            gene_name    = gene_name,
            protein_db   = protein_db,
            ir_boundaries= ir_boundaries,
            gene_catalog = gene_catalog,
            threads      = threads,
            ref_proteins = ref_proteins,
            relatives    = relatives,
        )

    # Exonerate runs on one core, and the genes are independent of each other: they are
    # searched side by side. map() returns them in gene order, whatever finishes first.
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=max(1, int(threads or 1))) as pool:
        for hits in pool.map(one, genes):
            features.extend(hits)

    return features
