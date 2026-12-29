#!/usr/bin/env python3
"""
Plastanno — Main pipeline
Hybrid annotation: Engine A (reference) + Engine B (model)
with reconciliation layer.
"""
import io
import time
from collections import Counter
from pathlib import Path
from typing import Optional

from . import __version__

from .core.feature  import Feature
from .core.reconcile import reconcile


# ── Paths ─────────────────────────────────────────────────────────────────────
from .paths import db_root, config_dir
BASE_DIR    = db_root()
BLAST_DB    = str(BASE_DIR / "blast_db"    / "genus_reps")
PROTEIN_DB  = str(BASE_DIR / "protein_db")
TRNA_DB_DIR = BASE_DIR / "trna_db"
EXON_DB     = str(BASE_DIR / "exon_db"    / "trna_exon")
RRNA_DB_DIR = BASE_DIR / "rrna_db"
HMM_DIR     = BASE_DIR / "hmm_db"         / "hmm_profiles"
GENE_CAT    = str(config_dir() / "gene_catalog.json")

RRNA_DBS = {
    "rrn16" : str(RRNA_DB_DIR / "rrn16"),
    "rrn23" : str(RRNA_DB_DIR / "rrn23"),
    "rrn4.5": str(RRNA_DB_DIR / "rrn45"),
    "rrn5"  : str(RRNA_DB_DIR / "rrn5"),
}


# ── Pipeline ──────────────────────────────────────────────────────────────────

_DNA = frozenset("ACGTRYSWKMBDHVN")


class InputError(ValueError):
    """The input file is not one plastome in FASTA format."""


def read_genome(path):
    """The single sequence of a FASTA file. Says what is wrong when there is not exactly one."""
    from Bio import SeqIO
    try:
        # utf-8-sig: some editors put an invisible mark before the first ">"
        with open(path, encoding="utf-8-sig") as fh:
            text = fh.read()
    except IsADirectoryError:
        raise InputError("%s is a directory; use 'plastanno batch' for a directory." % path) from None
    except UnicodeDecodeError:
        raise InputError("%s is not a text file. If it is compressed, unpack it first." % path) from None
    if text.strip() and not text.lstrip().startswith(">"):
        raise InputError("%s is not a FASTA file: a FASTA file begins with '>'." % path)
    records = [r for r in SeqIO.parse(io.StringIO(text.lstrip()), "fasta") if len(r.seq)]
    if len(records) != 1:
        raise InputError(
            "%s holds %s. Plastanno annotates one complete plastome per file%s"
            % (path, "%d sequences" % len(records) if records else "no sequence in FASTA format",
               ": put each genome in a file of its own and use 'plastanno batch', or join the "
               "contigs of one genome first." if records else "."))
    other = {c: n for c, n in Counter(str(records[0].seq).upper()).items() if c not in _DNA}
    if other:
        raise InputError("%s is not a DNA sequence: it holds %s. Allowed are A, C, G, T, N and the "
                         "other IUPAC codes for DNA." % (path, ", ".join(
                             "%r (%d)" % (c, n) for c, n in sorted(other.items())[:6])))
    return records[0]


def run(
    input_fasta : str,
    output_dir  : str,
    prefix      : Optional[str] = None,
    threads     : int = 4,
    no_plot     : bool = False,
    reference   : Optional[str] = None,
    use_trnascan: bool = False,
    organism    : Optional[str] = None,
    verbose     : bool = False,
    mode        : str = "pooled",
    trna_mode   : str = "hybrid",
    exon_mode   : str = "aragorn",
    intron_mode : str = "glocal",
    locus_tag_prefix: Optional[str] = None,
) -> dict:
    """
    Main annotation pipeline.

    Steps:
      1. Read FASTA
      2. IR boundary detection
      3. Closest relative finding
      4A. Engine A: Exonerate CDS (reference-based)
      4B. Engine B: HMM scan + tRNA + rRNA (model-based)
      5. Reconciliation
      6. Special cases
      7. Output
    """
    import json

    if mode not in ("legacy", "pooled"):
        raise ValueError("unknown reconciliation mode %r (legacy|pooled)" % mode)
    if trna_mode not in ("legacy", "hybrid"):
        raise ValueError("unknown tRNA mode %r (legacy|hybrid)" % trna_mode)
    if exon_mode not in ("legacy", "aragorn"):
        raise ValueError("unknown exon mode %r (legacy|aragorn)" % exon_mode)
    if intron_mode not in ("legacy", "glocal"):
        raise ValueError("unknown intron mode %r (legacy|glocal)" % intron_mode)
    # Hybrid is the default, so its dependency is checked before any work starts
    # rather than at step 6b. Failing after Exonerate, the HMM search and
    # reconciliation have run wastes minutes to report a missing binary.
    if trna_mode == "hybrid":
        from .identify.trna_hybrid import require_trnascan
        require_trnascan()

    t_start = time.time()
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # ── Step 1: Read FASTA ────────────────────────────────────────────────────
    print("\n[1/7] Reading input FASTA...")
    record     = read_genome(input_fasta)
    genome_seq = str(record.seq).upper()       # lower case is soft-masking, not another base
    accession  = record.id
    genome_len = len(genome_seq)
    from .output.writers import _sanitize_id, output_name
    asked      = prefix
    prefix     = output_name(prefix or _sanitize_id(accession))
    print(f"      {accession} — {genome_len:,} bp")
    if asked and asked != prefix:
        print(f"      NOTE: '{asked}' is written '{prefix}' in the output. NCBI takes names without\n"
              f"            spaces and with fewer than 50 characters. Choose another with --prefix.")

    # Load gene catalog
    with open(GENE_CAT) as f:
        gene_catalog = json.load(f)

    # ── Step 2: IR boundary detection ────────────────────────────────────────
    print("\n[2/7] Detecting IR/LSC/SSC boundaries...")
    t2 = time.time()
    from .identify.ir_detector import detect_ir_boundaries, IRSearchTimeout
    run_warnings = []
    try:
        ir_boundaries = detect_ir_boundaries(genome_seq)
    except IRSearchTimeout as e:
        # The run continues as for a plastome without an IR, and says so in the
        # report: an annotation with a warning is worth more than a traceback.
        ir_boundaries = {"LSC": (0, genome_len)}
        run_warnings.append(
            "IR search not completed (%s); genome annotated as single-copy. Genes of "
            "the inverted repeat may be annotated in one copy only." % e)
        print("      WARNING: %s" % run_warnings[-1])
    if ir_boundaries is None:
        ir_boundaries = {"LSC": (0, genome_len)}   # IR-lacking / single-copy plastome
        print("      No IR pair >= 10 kb found — treating as single-copy (LSC only)")
    for region, (s, e) in ir_boundaries.items():
        # a region that crosses position 1 has e < s; positions are 1-based, as in the report
        print(f"      {region}: {s+1:,} - {e:,} ({(e-s) % genome_len or genome_len:,} bp)")
    print(f"      ({time.time()-t2:.1f}s)")

    # ── Step 3: Closest relatives ────────────────────────────────────────────
    print("\n[3/7] Finding closest relatives...")
    t3 = time.time()
    from .identify.closest_rel import find_closest_relatives
    rel_result = find_closest_relatives(
        genome_seq  = genome_seq,
        blast_db    = BLAST_DB,
        gene_catalog= gene_catalog,
        top_n       = 10,
        threads     = threads,
    )
    relatives = rel_result["relatives"]
    print(f"      {len(relatives)} relatives ({time.time()-t3:.1f}s)")
    if relatives:
        top = relatives[0]
        print(f"      Top: {top['accession']} "
              f"({top['pident']:.1f}%) "
              f"{top.get('genus','')} "
              f"{top.get('family','')}")

    # ── Step 4A: Engine A — Reference-based CDS ───────────────────────────────
    print("\n[4A/7] Engine A: Reference-based annotation...")
    t4a = time.time()
    from .identify.engine_a import run_engine_a, load_reference_proteins
    ref_proteins = None
    if reference:
        ref_proteins = load_reference_proteins(reference)
        if not ref_proteins:
            raise InputError("--reference %s: no CDS could be read from it; it must be an "
                             "annotated plastome in GenBank format." % reference)
        print(f"      Using --reference {reference}: "
              f"{len(ref_proteins)} genes overlaid (auto fallback to DB)")
    features_a = run_engine_a(
        genome_seq   = genome_seq,
        ir_boundaries= ir_boundaries,
        relatives    = relatives,
        protein_db   = PROTEIN_DB,
        gene_catalog = gene_catalog,
        threads      = threads,
        ref_proteins = ref_proteins,
    )
    cds_a  = sum(1 for f in features_a if f.gene_type=="CDS")
    rrna_a = sum(1 for f in features_a if f.gene_type=="rRNA")
    print(f"      CDS: {cds_a} rRNA: {rrna_a} ({time.time()-t4a:.1f}s)")

    # ── Step 4B: Engine B — Model-based annotation ────────────────────────────
    print("\n[4B/7] Engine B: Model-based annotation...")
    t4b = time.time()
    from .identify.engine_b import run_engine_b
    features_b = run_engine_b(
        exon_mode=exon_mode,
        genome_seq   = genome_seq,
        ir_boundaries= ir_boundaries,
        relatives    = relatives,
        hmm_dir      = str(HMM_DIR),
        trna_db_dir  = TRNA_DB_DIR,
        exon_db      = EXON_DB,
        rrna_dbs     = RRNA_DBS,
        gene_catalog = gene_catalog,
        threads      = threads,
        use_trnascan = use_trnascan,
    )
    cds_b  = sum(1 for f in features_b if f.gene_type=="CDS")
    trna_b = sum(1 for f in features_b if f.gene_type=="tRNA")
    rrna_b = sum(1 for f in features_b if f.gene_type=="rRNA")
    print(f"      CDS: {cds_b} tRNA: {trna_b} rRNA: {rrna_b} "
          f"({time.time()-t4b:.1f}s)")

    # ── Step 5: Reconciliation ────────────────────────────────────────────────
    print("\n[5/7] Reconciliation (mode=%s)..." % mode)
    t5 = time.time()
    if mode == "pooled":
        from .core.reconcile import reconcile_pooled
        annotations = reconcile_pooled(
            engine_a    = features_a,
            engine_b    = features_b,
            genome_seq  = genome_seq,
            gene_catalog= gene_catalog,
            ir_boundaries= ir_boundaries,
        )
    else:
        annotations = reconcile(
            engine_a    = features_a,
            engine_b    = features_b,
            genome_seq  = genome_seq,
            gene_catalog= gene_catalog,
            ir_boundaries= ir_boundaries,
        )

    high   = sum(1 for a in annotations if a.flag=="HIGH")
    medium = sum(1 for a in annotations if a.flag=="MEDIUM")
    review = sum(1 for a in annotations if a.flag=="NEEDS_REVIEW")
    print(f"      Total: {len(annotations)} genes "
          f"(HIGH={high} MEDIUM={medium} REVIEW={review}) "
          f"({time.time()-t5:.1f}s)")

    # ── Step 6: Special cases ─────────────────────────────────────────────────
    print("\n[6/7] Handling special cases...")
    from .annotate.special_cases import run_all_special_cases, RPS12_ABSENT
    annotations, changes = run_all_special_cases(
        annotations  = annotations,
        genome_seq   = genome_seq,
        ir_boundaries= ir_boundaries,
        gene_catalog = gene_catalog,
        protein_db   = PROTEIN_DB,
        trna_db_dir  = TRNA_DB_DIR,
    )
    for change in changes:
        print(f"      {change}")
        if change.startswith(RPS12_ABSENT):
            run_warnings.append(change)

    # ── Step 6b: Splice-site refinement (multi-exon CDS) ──────────────────────
    from .annotate.refine_splice import refine_all
    n_refined = refine_all(annotations, genome_seq, gene_catalog, protein_db=PROTEIN_DB)
    if n_refined:
        print(f"      Splice-site refined: {n_refined} multi-exon CDS")

    # Last of the CDS steps, on the final reading frames and the final gene names.
    from .annotate.special_cases import settle_start
    n_start = [a.gene_name for a in annotations if settle_start(a, genome_seq)]
    if n_start:
        print("      Start codon corrected: %s" % ", ".join(sorted(n_start)))
    from .annotate.special_cases import mark_pseudogenes
    for name, why in mark_pseudogenes(annotations, genome_seq, ir_boundaries):
        print("      %s: %s" % (name, why))

    # ── Step 6b-ii: hybrid tRNA boundaries ────────────────────────────────────
    #
    # Placed HERE, after reconciliation and after the special cases, and not in
    # Engine B where it started. Every step that decides the inventory --
    # reconcile._select clustering same-name features that overlap at all, and
    # the name normalisation that reads IR membership -- has already run, on
    # legacy coordinates. So "legacy decides which loci exist, tRNAscan-SE
    # decides only where the intron-free ones begin and end" stops being an
    # intention and becomes a property of the call order.
    #
    # Invariance is structural rather than measured: apply_trnascan_geometry
    # writes only .start, .end, .exons and .notes on features that are already
    # in `annotations`. It never appends to the list, removes from it, or
    # filters it. There is no path by which the inventory, the identities, the
    # copy multiplicity, the IR copies, the CDS or the rRNA can change. The
    # check below is therefore a guard against a future edit breaking that
    # property, not evidence that it holds today.
    if trna_mode == "hybrid":
        from .identify.trna_hybrid import (run_trnascan_windows,
                                           apply_trnascan_geometry,
                                           include_his_g1)
        from collections import Counter as _Counter
        print("\n[6b] tRNA boundaries from tRNAscan-SE (hybrid)...")

        def _inv(anns):
            return _Counter((a.gene_name, a.gene_type, a.strand) for a in anns)

        before = _inv(annotations)
        trnas = [a for a in annotations if a.gene_type == "tRNA"]
        ts_hits = run_trnascan_windows(genome_seq, trnas)
        print(f"      tRNAscan-SE (around the known tRNAs): {len(ts_hits)} tRNAs")
        diag = []
        apply_trnascan_geometry(trnas, ts_hits, genome_len, diagnostics=diag)
        for d in diag:
            print(f"      [hybrid] {d}")
        n_his = include_his_g1(trnas, genome_seq)
        if n_his:
            print(f"      tRNA-His: 5' end moved to the encoded G-1 ({n_his})")
        after = _inv(annotations)
        if before != after:
            raise RuntimeError(
                "hybrid tRNA geometry changed the annotation inventory; this "
                "must be impossible. gained=%r lost=%r"
                % (dict(after - before), dict(before - after)))
        moved = sum(1 for a in trnas
                    if any(n == "geometry_source=tRNAscan-SE" for n in a.notes))
        print(f"      boundaries replaced: {moved} / {len(trnas)} tRNA "
              f"(inventory unchanged: {sum(before.values())} features)")

    # ── Step 6b-iii: intron-bearing tRNA boundaries ───────────────────────────
    #
    # Here for the same reason as 6b-ii, and the reason is not stylistic: this
    # started life inside Engine B, and moving a feature there turned a boundary
    # change into an inventory change, because reconcile._select clusters
    # same-name features that overlap *at all*. Two duplicates nudged onto new
    # boundaries stopped overlapping and both survived. By this point every step
    # that decides which loci exist has already run.
    #
    # refine_intron_trna writes only .start, .end, .exons and .notes on features
    # already in `annotations`. The guard below does not prove that; it catches
    # a future edit that breaks it.
    if intron_mode == "glocal":
        from .identify.intron_refine import refine_intron_trna, recover_exon_pair
        from collections import Counter as _Counter2
        print("\n[6b-iii] intron-bearing tRNA boundaries (glocal exon vote)...")

        def _inv3(anns):
            return _Counter2((a.gene_name, a.gene_type, a.strand) for a in anns)

        # This one may change a strand or drop a duplicate, so it runs before the guard.
        diag0 = []
        recover_exon_pair(annotations, genome_seq, EXON_DB, genome_len, diagnostics=diag0)
        for d in diag0:
            print(f"      [intron] {d}")

        before3 = _inv3(annotations)
        trnas3 = [a for a in annotations if a.gene_type == "tRNA"]
        diag3 = []
        n3 = refine_intron_trna(trnas3, genome_seq, EXON_DB,
                                genome_len, diagnostics=diag3)
        for d in diag3:
            print(f"      [intron] {d}")
        after3 = _inv3(annotations)
        if before3 != after3:
            raise RuntimeError(
                "intron tRNA refinement changed the annotation inventory; this "
                "must be impossible. gained=%r lost=%r"
                % (dict(after3 - before3), dict(before3 - after3)))
        print(f"      boundaries re-placed: {n3} (inventory unchanged: "
              f"{sum(before3.values())} features)")

    # ── Step 6b-iv: gene ends against related plastomes ───────────────────────
    # The last step that may move a CDS or an rRNA, or add a gene. It needs the final names and
    # the final tRNAs: all gene ends of the genome together choose its relatives.
    from .annotate import settle_ends
    from .annotate.relatives import panel
    annotations, _told, _log, _ranked = settle_ends.run(annotations, genome_seq, gene_catalog)
    near = [dict(zip(("accession", "species", "genus", "family"), panel().genomes[g]), identity=100 * s)
            for g, s in _ranked[:5]]
    print("\n[6b-iv] gene ends against related plastomes (nearest: %s)"
          % (", ".join(x["species"] for x in near[:3]) or "none"))
    for line in _log:
        print(f"      {line}")

    # ── Step 6c: Finalise annotation content ──────────────────────────────────
    # Every check that can change a feature runs here, once, BEFORE the counts below
    # are printed and before any file is written. It used to sit inside the writer,
    # so the summary described a different state from the files on disk.
    from .core.finalize import finalize_qc, assign_cds_products, merge_same_calls
    annotations, _same = merge_same_calls(annotations)
    if _same:
        print("      Written once, two calls on the same coordinates: %s"
              % ", ".join(a.gene_name for a in _same))
    finalize_qc(annotations, genome_seq)
    from .core.reconcile import revoke_implausible_rescues
    annotations, _revoked = revoke_implausible_rescues(annotations, genome_seq)
    if _revoked:
        print("      Rescued calls revoked by the final QC: %d (%s)"
              % (len(_revoked), ", ".join(a.gene_name for a in _revoked)))
    _named, _unnamed = assign_cds_products(annotations, gene_catalog)
    if _unnamed:
        print(f"      CDS without a protein name in the catalog: {_unnamed} "
              "(the gene symbol is written as /product)")
    # Last of all: flag every CDS that NCBI's validator would reject. It runs after the
    # rescue gate on purpose -- it warns about the annotation and must not change it.
    from .core.finalize import submission_check
    _unsubmittable = submission_check(annotations, genome_seq)
    if _unsubmittable:
        print("      CDS to check before submission: %d (flagged NEEDS_REVIEW, "
              "listed in the report)" % len(_unsubmittable))

    # The flags last, on the final ends (core/flags.py).
    from .core.coords import transcript_parts
    from .core.flags import set_flags
    from .annotate.relatives import whole
    set_flags(annotations, _told, lambda a: len(whole(transcript_parts(a, genome_len), genome_len)))

    high   = sum(1 for a in annotations if a.flag == "HIGH")
    medium = sum(1 for a in annotations if a.flag == "MEDIUM")
    review = sum(1 for a in annotations if a.flag == "NEEDS_REVIEW")

    # ── Step 7: Output ────────────────────────────────────────────────────────
    print("\n[7/7] Writing output files...")
    from .output.writers import write_all
    files = write_all(
        annotations  = annotations,
        genome_seq   = genome_seq,
        accession    = accession,
        genome_len   = genome_len,
        ir_boundaries= ir_boundaries,
        relatives    = near,
        run_warnings = run_warnings,
        out_dir      = out_dir,
        prefix       = prefix,
        no_plot      = no_plot,
        organism     = organism,
        locus_tag_prefix = locus_tag_prefix,
        elapsed      = time.time() - t_start,
    )
    for f in files:
        print(f"      ✅ {f}")

    # The run has not succeeded until the files have. Every required output must
    # exist, carry content and parse in its own format; anything else raises, and
    # the caller turns that into a non-zero exit code. Reporting success while a
    # writer had silently been removed is how a whole batch was once recorded as
    # annotated with no GenBank file on disk.
    from .output.verify import verify_outputs
    verify_outputs(out_dir, _sanitize_id(prefix))

    # Provenance sidecar. A new file, so no existing output is altered: the
    # reconciliation MODE is an algorithm fact and does not belong in
    # annotation_schema, which describes the output FORMAT. Both modes currently
    # emit the same field structure, so both are schema 1.
    _write_provenance(out_dir, _sanitize_id(prefix), mode, genome_len, len(annotations),
                      input_fasta, trna_mode=trna_mode,
                      exon_mode=exon_mode, intron_mode=intron_mode)

    elapsed = time.time() - t_start
    n_genes = len(annotations)

    print(f"\n{'='*60}")
    print(f"  Done in {elapsed:.1f}s — {n_genes} genes annotated")
    print(f"  HIGH={high} MEDIUM={medium} NEEDS_REVIEW={review}")
    print(f"{'='*60}\n")

    return {
        "annotations" : annotations,
        "ir_boundaries": ir_boundaries,
        "relatives"   : relatives,
        "elapsed"     : elapsed,
    }


def _write_provenance(out_dir, prefix, mode, genome_len, n_genes, input_fasta,
                      trna_mode="hybrid", exon_mode="aragorn",
                      intron_mode="glocal"):
    """Record what produced this annotation, beside it.

    Kept out of the GenBank and GFF3 files on purpose: adding a line to those
    would change legacy output that the frozen benchmark record depends on.
    """
    import hashlib, json as _json, os, subprocess, sys
    from pathlib import Path as _P

    def _sha(path):
        try:
            h = hashlib.sha256()
            with open(path, "rb") as fh:
                for c in iter(lambda: fh.read(1 << 20), b""):
                    h.update(c)
            return h.hexdigest()
        except OSError:
            return None

    # The commit is this program's only when the repository is this program's: an installed
    # copy may lie inside a repository of the user's, whose commit says nothing about it.
    here = _P(__file__).resolve().parent
    git = lambda *a: subprocess.run(["git", *a], capture_output=True, text=True, cwd=str(here),
                                    timeout=10).stdout.strip()
    try:
        top = git("rev-parse", "--show-toplevel")
        commit = (git("rev-parse", "HEAD") or None) if top and _P(top).resolve() == here.parent else None
    except Exception:
        commit = None
    from .core import trna_policy as _tp
    prov = {
        # annotation_schema describes the output FORMAT. This change alters no
        # field structure -- only which VALUES the identity logic produces -- so
        # the schema stays 1 and the policy is versioned separately.
        "plastanno_version": __version__,
        "annotation_schema": 1,
        "trna_identity_policy_version": _tp.POLICY_VERSION,
        "reconciliation_mode": mode,
        "trna_mode": trna_mode,
        "exon_mode": exon_mode,
        "intron_mode": intron_mode,
        "plastanno_commit": commit,
        "database_root": str(BASE_DIR),
        "input_fasta": str(input_fasta),
        "input_sha256": _sha(input_fasta),
        "genome_length": genome_len,
        "genes_annotated": n_genes,
        "command": " ".join(sys.argv),
    }
    try:
        _P(out_dir, "%s.provenance.json" % prefix).write_text(
            _json.dumps(prov, indent=2))
    except OSError as exc:
        # Losing the provenance sidecar in silence is the worst of the silent
        # failures in this codebase: every gated comparison in benchmark_v3/ is
        # anchored on the commit, database root and input hash recorded here, and
        # a run without it cannot be placed. The annotation itself is unaffected,
        # so this warns rather than aborting.
        print("      WARNING: could not write %s.provenance.json (%s). The "
              "annotation is complete but this run is NOT reproducible from its "
              "own output." % (prefix, exc))
