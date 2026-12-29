# Plastanno architecture

Current as of 3.3.0. Where this document and the code disagree, the code is
right — the previous version of this file described the pre-3.0.0 scoring and
was three months stale.

## Pipeline

`plastanno/pipeline.py::run()` orchestrates the steps; the `Step N` comments in
that file are the authoritative numbering.

| Step | Module | What it does |
|---|---|---|
| 1 | `pipeline` | read a single plastome record from FASTA |
| 2 | `identify/ir_detector` | self-BLASTN (word size 11; retried once at 28 when it exceeds 300 s); longest minus-strand HSP ≥ 10 kb, followed base by base over position 1 when the file begins or ends in the repeat → `{LSC, IRb, SSC, IRa}`. Returns `None` for IR-lacking plastomes, and the whole genome is then one `LSC` region; the same when both searches exceed the limit, with a warning in the `.report` |
| 3 | `identify/closest_rel` | BLAST against `blast_db/genus_reps` (2,899 genomes); the ten best set the order in which Engine A tries the reference proteins, see below |
| 4A | `identify/engine_a` | Exonerate `protein2genome` per gene against `protein_db/`, both IR copies for IR genes; a gene whose catalog region gives no hit reaching 0.6× its expected length is also searched in IRb and IRa, then in the rest of the genome, and those hits carry an `[IR search]` note; rRNA via BLAST, the ends of rrn16 and rrn4.5 then set on their conserved first and last bases (`anchor_rrna_ends`) → `s_ref`. Genes are searched side by side, one thread each |
| 4B | `identify/engine_b` | 6-frame translation → `hmmsearch` (CDS); ARAGORN + tRNAscan-SE + BLAST (tRNA); BLAST (rRNA) → `s_model` |
| 5 | `core/reconcile` | candidate selection — see below |
| 6 | `annotate/special_cases` | CAU disambiguation, *rps12* trans-splicing, short first exons, internal-stop QC |
| 6b | `annotate/refine_splice`, `identify/trna_hybrid`, `identify/intron_refine` | boundary refinement. `refine_all` runs, in order: exon-panel junctions of multi-exon CDS (a gene marked `keep_ends`, rpl2, keeps its ends); the terminal stop (trim a short read-through, complete a truncated 3' end; `[3' completed]`); the start codon (move a start that is not a start codon to the best-supported one nearby; `[start moved]`). `special_cases.settle_start` then corrects the start of complete CDS (a codon that starts nothing gives way to the nearest in-frame ATG, also in the first exon of a gene with introns; ycf1 GTG or ACG to an ATG within ten codons; petN to the ATG of MDIVSLAW). Then intron-free tRNA ends, from tRNAscan-SE run on windows of 100 bp each side of the known tRNAs (`run_trnascan_windows`), the G at position −1 of trnH (`include_his_g1`), and intron-bearing tRNA exons: a gene called as one piece gets its second exon back (`recover_exon_pair`), then the exons are placed by vote, with the junction set so that the anticodon stem folds (`_settle_junction`) |
| 6b-iv | `annotate/settle_ends`, `annotate/relatives` | gene ends against related plastomes: moves ends of CDS and rRNA, builds a CDS again, adds a missing CDS (`[relatives]`), see below |
| 6c | `core/finalize`, `core/reconcile`, `core/flags` | `finalize_qc` (which also marks an ACG start for the RNA-editing exception; a GTG start is not marked), `revoke_implausible_rescues`, CDS products from the catalog, then `submission_check`: a CDS that would fail NCBI validation, is NEEDS_REVIEW (`[submission]`); last, `flags.set_flags` sets the flag and the confidence of every gene |
| 7 | `output/writers` | `.gb .gff3 .tbl .fsa .faa .ffn .frn .report .provenance.json .trna_alternatives.tsv` |

Steps 6b to 6b-iii run **after** everything that decides which loci exist. (Only 6b-iv, after them, may add a
CDS.) That ordering is load-bearing, not stylistic: `_select` clusters same-name features that overlap
at all, so moving a boundary earlier in the pipeline turns a boundary change into
an inventory change — two IR duplicates nudged apart stopped overlapping and both
survived.

## Candidate selection (`--mode pooled`, the default)

Both engines propose candidates; they are pooled by gene name and one is kept per
locus.

- **both engines found it** — keep Engine B's coordinates when its ORF check
  passes, or is at least as good as Engine A's; substitute A only otherwise.
- **one engine found it** — keep it. This rescue is what lifts inventory.
- **same name, too far apart to be one locus** — for an IR-duplicated gene those
  are the two copies and both are kept; otherwise ORF validity decides.

**Agreement between the engines earns no score bonus.** The H3 ablation found
that the cross-engine integration in the older `reconcile()` — AB matching, the
coordinate-donor rule, the agreement boost, conflict resolution — bought no
detectable improvement in strict CDS coordinate concordance over pooling the same
candidates through the same selector. What did help was Engine B's coordinates:
on the development set Engine B alone had the best strict CDS precision. So the
candidates were kept and the integration dropped. `--mode legacy` restores it.

### The score

Every feature is scored on single-engine signals only: `{ref, orf}` for a CDS
Engine A found, `{model, orf}` otherwise, as a weighted mean over the signals
actually available, renormalised to 1. There is no overlap term — in pooled mode
`s_overlap` is zero by construction.

This is a **candidate-selection score**: it ranks candidates for one locus and
nothing more. Up to 3.2.2 it also gave the flag (≥ 0.8 HIGH, ≥ 0.5 MEDIUM), which was no use to
anyone: on development genomes a HIGH CDS had its ends as in GenBank in 84 % and a MEDIUM one in 90 %.
The flag that is written now comes from the related plastomes, below. An earlier version of
this document gave a fixed-weight formula
`C = 0.4·S_overlap + 0.2·S_ref + 0.2·S_model + 0.2·S_orf`; that formula is gone,
and it capped any single-engine feature at 0.4 and forced NEEDS_REVIEW.

`_select` then union-finds features into per-locus clusters (same name + any
overlap → duplicate fragments; different names + reciprocal overlap > 0.5 and
length ratio > 0.5 → paralog cross-hit), keeps the best per cluster, and drops
CDS whose spliced length is below 0.6× expected. `rps12` passes through untouched
and is handled in step 6.

**A dropped locus is rescued (3.0.1).** When both engines found a gene, the call
not kept is held aside. If the kept call does not survive `_select` -- typically a
fragment removed by the length filter, while the other engine had the complete
gene -- the held-aside call is tried: `_select` is re-run on copies of the
survivors plus the candidate, and the candidate is added only if every survivor
comes back unchanged, so nothing that would have been output can move or vanish.
After the final QC, a rescued CDS that is flagged NEEDS_REVIEW or contains an
in-frame stop is withdrawn (`reconcile.revoke_implausible_rescues`). ndhA is the
gene this most often recovers.

**No second copy from Engine A alone (3.2.1).** Engine B searches the whole genome,
so a true second copy of a CDS is found by both engines. A copy that only Engine A
reports is dropped when Engine B supports the gene elsewhere, unless the copy touches
an inverted repeat or is HIGH (`reconcile.drop_unsupported_copies`; ycf1 and rps12 are
left to step 6).

**Intron-bearing tRNA (3.2.1).** Before the tRNA sources are merged, a call with an intron is
dropped when the exons of none of the intron-bearing genes can be placed there
(`intron_refine.drop_false_pairs`): the best donor fits at 1.86 or more of 2.0 at every true locus
and at 1.28 or less at the false ones. A gene that no source reports is then searched by its
exons, with an intron of up to 6 kb for trnK-UUU (`find_lost_pairs`). The strand of a recovered
pair is the one most donors fit.

**Pseudogenes (3.2.1).** After the last repair, `special_cases.mark_pseudogenes` marks infA without
an open reading frame, a broken copy that is shorter than an intact copy of the same gene, and a
copy without a start codon outside the inverted repeat beside an intact one (the rpl23 of grasses
between rbcL and psaI). An rRNA copy that is cut short beside a complete one is marked too.
Every other broken CDS stays a CDS flagged NEEDS_REVIEW.

**Three known starts (3.2.2).** `special_cases.settle_start`, the last step on CDS starts, puts ndhB on
the ATG of MKAFHLLLF and psbC on the GTG of VETLFNG, where experiments found translation to begin;
most GenBank records have an ATG 54 and 36 bases before them. In rps18 the ATG before the repeats of
the grasses replaces the inner one (..DYRN-MSLI).

**rps12 without a call of exon 1 (3.2.2).** `special_cases.handle_rps12` builds the gene from the calls of the
engines. When that builds nothing, `annotate/rps12_search` compares residues 2-38 (exon 1) and 39-115 (exon 2) of the
reference proteins with the six frames, without gaps. If both lie in one open frame the gene is written in one piece
(green algae); otherwise the same reconstruction as before starts from these places, once for each copy. If this fails
as well, the pieces are left out and the `.report` names them.

**Related plastomes (3.3.0).** `data/gene_ends.npz` holds, for 4,400 published plastomes (development set,
up to three species of a genus), the 36 bases around every end of every gene: 18 in the exon, 18 outside.
`relatives.nearest` ranks the plastomes by these bases over all genes of the sample; `relatives.support` lays the
windows of the 20 nearest that have a gene (at most two of a genus) along each of its ends and counts where they
fit. `settle_ends.run` then does three things: `settle` moves an end, `rebuild` places a CDS with another
number of exons again, `missing` looks for a CDS that most relatives have. All need at least 5 relatives and 80 % of
them (90 % for rRNA). What a move may not do is in the docstring of the module: leave a closed frame, take
GTG for ATG, move an intron off GTGYG, touch a tRNA or the known starts of ndhB, psbC and ndhD. The reasons are
measured: ends of tRNA introns in published ferns are one base off the fold, and sequenced RNA supports
the motif against the published CDS introns. In lycophytes (`too_few`: the nearest plastome is of Lycopodiales, Selaginellales or
Isoetales) none of the three is done. The table has ten of them, most of the 20 nearest are other plants, and rRNA ends got worse.

**Edited stop codons (3.3.0).** One in five published fern CDS has a stop codon inside, removed by U-to-C editing.
Earlier versions cut or shifted such genes. `relatives.edits_stops` is true when most of the 20 nearest plastomes
have at least three such CDS. There, 70 % of the relatives are enough, the ends are looked for within 1,500 bases, and a
CDS may hold stop codons (up to 4 % of its codons). `finalize.edited_codons` lists them. The `.gb` gets
`/exception="RNA editing"` and the edited protein, the `.tbl` one `transl_except` per codon.

**Flags (3.3.0).** `core/flags.py`, after everything else. HIGH, MEDIUM and NEEDS_REVIEW are the share of related
plastomes with the same ends (90 %, 50 %), at the end where it is smallest. A CDS that NCBI's validator would reject is
NEEDS_REVIEW whatever the relatives say.

**Files for GenBank (3.2.2).** The `.fsa` carries the sequence under the name used in the `.tbl`, because
table2asn drops every feature when the names differ; `verify` compares the two. In the `.tbl` the gene name (and
the `locus_tag`, only with `--locus-tag-prefix`) stands on the gene feature alone: table2asn passes it on by
position, which keeps the two copies of the inverted repeat apart. Flags are in the `.report`, `.gb` and `.gff3`.

**External programs (3.2.1).** All are run through `identify/external.run_tool`, which raises
`ToolError` when the program is missing or returns an error. Only the panel of `refine_splice`
goes on without BLAST, with a warning, and tRNAscan-SE has its own check.

## Provenance

Every annotation is a `Feature` (`core/feature.py`) carrying its source engine,
the component scores, the flag, exons, pseudogene status and free-form notes. The
writers propagate all of it into GenBank `/note` and GFF3 attributes, and into
`.provenance.json`.

## Databases

Counts are from the published 3.0.0 bundle.

    database/
    ├── blast_db/           genus representatives (BLAST nucleotide DB)
    ├── protein_db/         per-gene amino-acid sequences for Exonerate (403 files)
    ├── hmm_db/             profile HMMs for 88 genes
    ├── trna_db/            tiered tRNA (genus / family / global)
    ├── exon_db/            exon sequences for intron-bearing tRNA
    ├── rrna_db/            full-length rRNA
    ├── boundary_db/        exon panel and length templates
    ├── exon_templates.json (package: plastanno/data/, with gene_ends.npz)
    └── gene_catalog.json   per-gene region, n_exons, expected_len

`all_profiles.hmm` holds **168 records for those 88 genes**: 80 of them appear
twice, byte-identical, and the 8 added in 3.0.0 appear once. Quote the gene
count, not the record count — an earlier version of this file said "168
profiles", which reads as 168 genes. hmmsearch therefore scans 80 profiles twice
on every genome; deduplicating the file is a free saving nobody has taken.

Two caveats that have each cost debugging time:

- **`gene_catalog.json` exists twice.** `paths.config_dir()` prefers the packaged
  `plastanno/data/gene_catalog.json` and falls back to `database/gene_catalog.json`
  only if that is absent. Edits to the latter are inert while the former exists.
- **The closest relatives matter outside the angiosperms.** Engine A tries at most five proteins per gene. Those
  of a close relative go first, but the proteins come from 587 genomes and the relatives from
  2,899: in 662 of 718 angiosperm genomes none of the first five relatives had a protein there,
  and the first five of each file were used; in 35 of 37 other land plants one did. So the step
  can be made cheaper, but not dropped. Choosing the proteins nearest to the genome
  instead was measured and rejected (2026-12-26): exact CDS +1.25 points in non-angiosperms,
  −0.32 in angiosperms, and more CDS rejected by NCBI's validator.
- **The tRNA tiers do not engage.** `closest_rel` reads taxonomy from
  `database/splits/train.csv`, which is not shipped, so the genus and family tiers
  are skipped and everything uses `global`. Restoring the file was measured and
  rejected: the tiers did engage on 16 of 30 genomes, but tRNA identity was
  unchanged and the acceptor-stem score moved −0.008. Its absence is a decision.
