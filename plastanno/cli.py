#!/usr/bin/env python3
"""
Plastanno — Plastome Annotation Tool (command-line interface)
Hybrid: Reference-based (Engine A) + Model-based (Engine B)

Usage:
    plastanno run <input.fasta> [options]
    plastanno batch <input_dir> [options]
    plastanno fetch-db [--force]

Examples:
    plastanno run genome.fasta
    plastanno run genome.fasta --output results/ --threads 8
    plastanno batch genomes/ --output results/ --threads 8
"""
import argparse
import re
import sys
import time
from pathlib import Path


def _require_database():
    """Preflight: make sure the reference database is present before annotating.

    A fresh `conda install plastanno` / `pip install` ships only the code, not the
    ~266 MB database, so without this guard the first `plastanno run` dies deep in
    the pipeline with an opaque BLAST error. Fail early with the exact fix instead.
    """
    from plastanno.paths import database_ready, db_root, missing_database_files
    if not database_ready():
        print("ERROR: reference database not found (looked in: %s)" % db_root())
        print()
        print("Plastanno needs its ~266 MB reference database before it can annotate.")
        print("Download it once with:")
        print()
        print("    plastanno fetch-db")
        print()
        print("(or set $PLASTANNO_DB to a directory that already holds it).")
        sys.exit(1)
    missing = missing_database_files()
    if missing:
        print("ERROR: the reference database in %s is incomplete, or older than version 3.0.0."
              % db_root())
        print("Not found: %s" % ", ".join(missing))
        print()
        print("Download it again with:")
        print()
        print("    plastanno fetch-db --force")
        sys.exit(1)


def locus_tag_prefix(text):
    """NCBI's rule for the prefix: 3 to 12 letters and digits, a letter first."""
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]{2,11}", text):
        raise argparse.ArgumentTypeError(
            "%r is not a locus_tag prefix: 3 to 12 letters and digits, a letter first" % text)
    return text


def cmd_run(args):
    """Annotate a single plastome."""
    from plastanno.pipeline import run

    if not Path(args.input).exists():
        print(f"ERROR: Input file not found: {args.input}")
        sys.exit(1)
    _require_database()

    prefix = args.prefix or Path(args.input).stem
    output = args.output or "plastanno_output"

    print("=" * 60)
    from plastanno import __version__
    print(f"  Plastanno {__version__} — Plastome Annotation Tool")
    print("=" * 60)
    print(f"  Input  : {args.input}")
    print(f"  Output : {output}")
    print(f"  Threads: {args.threads}")
    print("=" * 60)

    result = run(
        input_fasta = args.input,
        output_dir  = output,
        prefix      = prefix,
        threads     = args.threads,
        no_plot     = args.no_plot,
        reference   = args.reference,
        use_trnascan= args.trnascan,
        organism    = args.organism,
        mode        = args.mode,
        trna_mode   = args.trna_mode,
        exon_mode   = args.exon_mode,
        intron_mode = args.intron_mode,
        locus_tag_prefix = args.locus_tag_prefix,
    )
    return result


def genome_files(input_dir):
    """The FASTA files of a directory, by their usual endings."""
    return sorted(p for p in Path(input_dir).glob("*")
                  if p.suffix.lower() in (".fasta", ".fa", ".fna", ".fas"))


def folder_name(path, all_paths):
    """The output folder of one genome: a.fasta gives a/, but a.fasta and a.fa keep their endings."""
    return path.stem if sum(p.stem == path.stem for p in all_paths) == 1 else path.name


def sample_names(paths):
    """{path: name of the genome in its outputs}: the name in each FASTA header, or, when two files have
    the same one there (every assembly called scaffold_1, say), the file names. No two are the same,
    so that the .fsa and .tbl files of a batch can be joined into one submission."""
    from plastanno.output.writers import _sanitize_id, output_name

    def header(path):
        with open(path, encoding="utf-8", errors="replace") as f:
            first = next((x for x in f if x.strip()), "").strip().lstrip("\ufeff")
        return first[1:].split()[0] if first.startswith(">") and first[1:].split() else path.stem

    names = [output_name(_sanitize_id(header(p))) for p in paths]
    if len({x.lower() for x in names}) < len(names):
        names, used = [], set()
        for p in paths:
            base = name = output_name(folder_name(p, paths))
            k = 1
            while name.lower() in used:
                k += 1
                name = output_name("%s_%d" % (base[:40], k))
            used.add(name.lower())
            names.append(name)
        print("NOTE: some of these files have the same name in their FASTA header, so the genomes are\n"
              "      called after the files.")
    return dict(zip(paths, names))


def cmd_batch(args):
    """Annotate multiple plastomes in a directory."""
    input_dir = Path(args.input_dir)
    fastas    = genome_files(input_dir)

    if not fastas:
        print(f"ERROR: No FASTA files in {input_dir}")
        sys.exit(1)
    _require_database()

    print(f"Found {len(fastas)} FASTA files")
    output = Path(args.output or "plastanno_batch_output")
    output.mkdir(parents=True, exist_ok=True)

    names = sample_names(fastas)
    results = []
    for i, fa in enumerate(fastas, 1):
        print(f"\n[{i}/{len(fastas)}] {fa.name}")
        try:
            from plastanno.pipeline import run
            result = run(
                input_fasta = str(fa),
                output_dir  = str(output / folder_name(fa, fastas)),
                prefix      = names[fa],
                threads     = args.threads,
                no_plot     = args.no_plot,
                reference   = args.reference,
                use_trnascan= args.trnascan,
                organism    = args.organism,
                mode        = args.mode,
                trna_mode   = args.trna_mode,
                exon_mode   = args.exon_mode,
                intron_mode = args.intron_mode,
            )
            results.append({
                "file"   : fa.name,
                "genes"  : len(result["annotations"]),
                "elapsed": result["elapsed"],
                "status" : "OK",
            })
        except Exception as e:
            print(f"  ERROR: {e}")
            results.append({
                "file"  : fa.name,
                "status": f"FAILED: {e}",
            })

    # Summary
    print(f"\n{'='*60}")
    print(f"Batch complete: {len(fastas)} genomes")
    ok   = sum(1 for r in results if r["status"]=="OK")
    fail = len(results) - ok
    print(f"  Success: {ok}  Failed: {fail}")
    if ok > 0:
        avg_genes = sum(
            r["genes"] for r in results if r["status"]=="OK"
        ) / ok
        avg_time  = sum(
            r["elapsed"] for r in results if r["status"]=="OK"
        ) / ok
        print(f"  Avg genes  : {avg_genes:.0f}")
        print(f"  Avg runtime: {avg_time:.1f}s")
    print(f"{'='*60}")
    if fail:
        # A batch that could not annotate every genome must not report success: a
        # caller reading only the exit status would otherwise record the failures
        # as if they had produced empty annotations.
        print(f"  {fail} genome(s) failed — see the status column above")
        sys.exit(1)


def cmd_fetch_db(args):
    """Download and install the reference database into the platform data dir."""
    from plastanno.fetch_db import fetch_db
    fetch_db(force=args.force)


def main():
    parser = argparse.ArgumentParser(
        description="Plastanno — Plastome Annotation Tool",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    # Prefer the running package's own __version__: it always matches the code
    # actually executing, whether from a source checkout or an installed package.
    # (Installed metadata alone can be stale — a leftover egg-info once made this
    # report an older release than the code being run.)
    try:
        from plastanno import __version__ as _ver
    except Exception:
        try:
            from importlib.metadata import version as _v
            _ver = _v("plastanno")
        except Exception:
            _ver = "unknown"
    parser.add_argument("--version", action="version", version=f"plastanno {_ver}")
    subparsers = parser.add_subparsers(dest="command")

    # run command
    run_parser = subparsers.add_parser(
        "run", help="Annotate a single plastome"
    )
    run_parser.add_argument("input",
        help="Input FASTA file")
    run_parser.add_argument("--output", "-o",
        help="Output directory (default: plastanno_output)")
    run_parser.add_argument("--prefix", "-p",
        help="Output file prefix (default: input filename)")
    run_parser.add_argument("--threads", "-t",
        type=int, default=4,
        help="Number of threads (default: 4)")
    run_parser.add_argument("--no-plot",
        action="store_true",
        help="Skip circular plot generation")
    run_parser.add_argument("--reference",
        help="Annotated reference plastome (GenBank) whose per-gene proteins are "
             "overlaid on the built-in DB for Engine A (automatic fallback to DB)")
    run_parser.add_argument("--organism",
        metavar="\"Genus species\"",
        help="taxon name written to ORGANISM/DEFINITION//organism; required for GenBank submission")
    run_parser.add_argument("--locus-tag-prefix",
        metavar="PREFIX", type=locus_tag_prefix,
        help="locus_tag prefix that NCBI registered for this genome; the genes in the .tbl are "
             "then numbered PREFIX_0001, PREFIX_0002, ... (default: no locus_tag)")
    run_parser.add_argument("--exon-mode",
        choices=["legacy", "aragorn"], default="aragorn",
        help="which call of an intron-bearing tRNA is preferred when two programs "
             "report the same one. aragorn (default): ARAGORN's structural call. "
             "legacy: the BLAST call against the exon database, kept for "
             "comparison with older versions.")
    run_parser.add_argument("--intron-mode",
        choices=["legacy", "glocal"], default="glocal",
        help="boundaries for the seven intron-bearing tRNA (trnA-UGC, trnI-GAU, "
             "trnL-UAA, trnK-UUU, trnV-UAC, trnG-UCC, trnG-GCC). glocal "
             "(default): each "
             "reference exon is aligned end to end inside the existing "
             "call's window and donors vote per coordinate, so the boundary "
             "comes from reference geometry rather than from where local "
             "similarity tails off. legacy: ARAGORN's structural intron call, "
             "which reproduces the frozen benchmark record. Verified on 645 "
             "pristine non-RefSeq genomes, 5178 loci: exact coordinates "
             "13.0%% -> 55.1%%, outer-exact 63.2%% -> 93.5%%, and 0 loci made "
             "worse. It never models the "
             "intron; the intron is the gap between the two exons. Inventory, "
             "naming and every other feature class are untouched.")
    run_parser.add_argument("--trna-mode",
        choices=["legacy", "hybrid"], default="hybrid",
        help="tRNA geometry. hybrid (default): intron-free tRNA boundaries are "
             "taken from tRNAscan-SE, while the set of loci, intron models and "
             "naming are unchanged. Validated on 99 held-out genomes from 89 "
             "families: acceptor stem +1.124 [+1.065, +1.182] on the intron-free "
             "class, and +1.163 restricted to families absent from development; "
             "intron-bearing loci, CDS, rRNA and the tRNA inventory all unmoved. "
             "Requires tRNAscan-SE on PATH, which is checked before the run starts. "
             "legacy: ARAGORN/exon-DB boundaries, "
             "no extra dependency, and what reproduces the frozen benchmark record.")
    run_parser.add_argument("--mode",
        choices=["legacy", "pooled"], default="pooled",
        help="reconciliation strategy. pooled (default): candidate pooling with a "
             "B-primary/A-rescue rule, choosing coordinates on ORF validity. "
             "legacy: the cross-engine integration layer, which chooses on "
             "closeness to the catalogued expected_len and therefore reproduces "
             "that constant's errors -- measured on 30 development genomes it "
             "returns petN at 96 bp in all 24 loci where the two differ because "
             "the catalog says 96, while the real length is 90. Exact CDS "
             "boundaries 84.1%% legacy against 86.2%% pooled. Kept for reproducing "
             "the frozen benchmark record. An unknown value exits non-zero.")
    run_parser.add_argument("--trnascan",
        action="store_true",
        help="Also run tRNAscan-SE as an extra tRNA source (must be on PATH)")

    # batch command
    batch_parser = subparsers.add_parser(
        "batch", help="Annotate multiple plastomes"
    )
    batch_parser.add_argument("input_dir",
        help="Directory containing FASTA files")
    batch_parser.add_argument("--output", "-o",
        help="Output directory")
    batch_parser.add_argument("--threads", "-t",
        type=int, default=4)
    batch_parser.add_argument("--no-plot",
        action="store_true")
    batch_parser.add_argument("--reference",
        help="Annotated reference plastome (GenBank) overlaid on Engine A's DB")
    batch_parser.add_argument("--organism",
        metavar="\"Genus species\"",
        help="taxon name written to ORGANISM/DEFINITION//organism; required for GenBank submission")
    batch_parser.add_argument("--exon-mode",
        choices=["legacy", "aragorn"], default="aragorn",
        help="which call of an intron-bearing tRNA is preferred when two programs "
             "report the same one. aragorn (default): ARAGORN's structural call. "
             "legacy: the BLAST call against the exon database, kept for "
             "comparison with older versions.")
    batch_parser.add_argument("--intron-mode",
        choices=["legacy", "glocal"], default="glocal",
        help="boundaries for the seven intron-bearing tRNA (trnA-UGC, trnI-GAU, "
             "trnL-UAA, trnK-UUU, trnV-UAC, trnG-UCC, trnG-GCC). glocal "
             "(default): each "
             "reference exon is aligned end to end inside the existing "
             "call's window and donors vote per coordinate, so the boundary "
             "comes from reference geometry rather than from where local "
             "similarity tails off. legacy: ARAGORN's structural intron call, "
             "which reproduces the frozen benchmark record. Verified on 645 "
             "pristine non-RefSeq genomes, 5178 loci: exact coordinates "
             "13.0%% -> 55.1%%, outer-exact 63.2%% -> 93.5%%, and 0 loci made "
             "worse. It never models the "
             "intron; the intron is the gap between the two exons. Inventory, "
             "naming and every other feature class are untouched.")
    batch_parser.add_argument("--trna-mode",
        choices=["legacy", "hybrid"], default="hybrid",
        help="tRNA geometry. hybrid (default): intron-free tRNA boundaries are "
             "taken from tRNAscan-SE, while the set of loci, intron models and "
             "naming are unchanged. Validated on 99 held-out genomes from 89 "
             "families: acceptor stem +1.124 [+1.065, +1.182] on the intron-free "
             "class, and +1.163 restricted to families absent from development; "
             "intron-bearing loci, CDS, rRNA and the tRNA inventory all unmoved. "
             "Requires tRNAscan-SE on PATH, which is checked before the run starts. "
             "legacy: ARAGORN/exon-DB boundaries, "
             "no extra dependency, and what reproduces the frozen benchmark record.")
    batch_parser.add_argument("--mode",
        choices=["legacy", "pooled"], default="pooled")
    batch_parser.add_argument("--trnascan",
        action="store_true",
        help="Also run tRNAscan-SE as an extra tRNA source")

    # fetch-db command
    fetch_parser = subparsers.add_parser(
        "fetch-db", help="Download the reference database (~266 MB) from Zenodo"
    )
    fetch_parser.add_argument("--force",
        action="store_true",
        help="Re-download even if a database is already present")

    args = parser.parse_args()

    if args.command == "run":
        # An incomplete or unparseable output set is a failed run, not a warning:
        # exit non-zero so a script, a workflow or a batch caller sees it. The
        # traceback is suppressed because the message already names every file.
        from plastanno.output.verify import OutputError
        from plastanno.identify.external import ToolError
        from plastanno.pipeline import InputError
        try:
            cmd_run(args)
        except (InputError, OutputError, ToolError) as e:
            print("\nERROR: %s" % e, file=sys.stderr)
            sys.exit(1)
    elif args.command == "batch":
        cmd_batch(args)
    elif args.command == "fetch-db":
        cmd_fetch_db(args)
    else:
        parser.print_help()
        sys.exit(1)


if __name__ == "__main__":
    main()
