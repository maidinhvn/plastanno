# Plastanno

**A hybrid, self-evaluating chloroplast-genome (plastome) annotator.**

[![CI](https://github.com/maidinhvn/plastanno/actions/workflows/ci.yml/badge.svg)](https://github.com/maidinhvn/plastanno/actions/workflows/ci.yml)
[![Software (Zenodo)](https://zenodo.org/badge/DOI/10.5281/zenodo.23073714.svg)](https://doi.org/10.5281/zenodo.23073714)
[![Reference databases (Zenodo)](https://zenodo.org/badge/DOI/10.5281/zenodo.20807994.svg)](https://doi.org/10.5281/zenodo.20807994)

Given a plastome FASTA, Plastanno predicts CDS, tRNA and rRNA features and writes
GenBank, GFF3, FASTA and report outputs — plus a circular plastome map. Its
defining design is **two independent engines that each propose candidates — one
reference-based, one model-based — pooled and resolved by a single selector that
keeps one feature per locus**, with a review flag and full provenance on every
feature. Boundaries are refined only after the inventory is settled, so a
boundary change can never add or remove a gene.

Earlier releases of this README quoted a held-out F1 and a head-to-head against
one other tool. Both have been withdrawn: the reference databases were built
before the evaluation split, so that "held-out" set was largely represented in
them, and the comparison used a scorer that has since been replaced. Measured
performance will be published with the manuscript, once the scorer and protocol
have had an independent review.

---

## How it works

A 7-step pipeline (`plastanno/pipeline.py`):

1. **Read FASTA** — single plastome record.
2. **IR detection** (`identify/ir_detector.py`) — self-BLASTN; the longest
   minus-strand HSP ≥ 10 kb defines the inverted-repeat pair → `{LSC, IRb, SSC, IRa}`.
3. **Closest relatives** (`identify/closest_rel.py`) — BLAST against genus
   representatives. It decides which reference proteins Engine A tries first, when a
   relative has proteins in the database. That is usual in ferns, gymnosperms and
   bryophytes and rare in angiosperms, where the same five are then tried.
4. **Two engines, in parallel:**
   - **Engine A — reference-based** (`identify/engine_a.py`): Exonerate
     `protein2genome` per gene (IR genes searched in both copies); rRNA via BLAST.
   - **Engine B — model-based** (`identify/engine_b.py`): CDS via 6-frame
     translation → `hmmsearch`; tRNA via ARAGORN + tRNAscan-SE + BLAST; rRNA via BLAST.
5. **Candidate selection** (`core/reconcile.py`, `--mode pooled`) — both engines'
   candidates are pooled by gene name and one is kept per locus: Engine B's
   coordinates when its ORF check passes, Engine A as a rescue otherwise, both
   copies for an IR-duplicated gene. Agreement between the engines earns no score
   bonus — an ablation found it bought nothing measurable. `--mode legacy`
   restores the older cross-engine reconciliation.
6. **Special cases** (`annotate/special_cases.py`) — CAU tRNA disambiguation,
   *rps12* trans-splicing, short first exons, internal-stop QC.
6b. **Boundary refinement** — multi-exon CDS splice sites; intron-free tRNA ends
   from tRNAscan-SE (`--trna-mode`); the intron call at intron-bearing tRNA loci
   from ARAGORN's own structural model rather than the exon database
   (`--exon-mode`); the seven intron-bearing tRNA by glocal exon placement
   (`--intron-mode`). This runs after the inventory is fixed, by design.

   Each of the four has a `legacy` setting that restores the 2.0.5 behaviour:
   `--mode`, `--exon-mode`, `--trna-mode`, `--intron-mode`. `plastanno run
   --help` gives the measurement behind each default.
6c. **Related plastomes** (`annotate/settle_ends.py`) — the finished gene ends are compared
   with those of 4,400 published plastomes. Where at least 80 % of the 20 nearest have an
   end elsewhere, it is moved there, if the gene remains sound; a gene that most of them
   have and the run did not find is looked for. See
   [Related plastomes](#related-plastomes).
7. **Output** (`output/writers.py`).

<p align="center">
  <img src="docs/figures/Fig1_pipeline.png" width="620"
       alt="The Plastanno pipeline: read FASTA, detect the inverted repeat, find
            closest relatives, run both engines, select one candidate per locus,
            apply special cases, refine boundaries, write output.">
</p>

`docs/figures/Fig2_selection.*` shows the selection layer in detail.

## Installation

**Supported platforms:** Linux and macOS. Windows is not supported directly (the
external tools and the helper shell scripts assume a Unix environment) — use
**WSL2** as a workaround.

Plastanno needs Python ≥ 3.9 with `biopython`, `pandas`, `numpy`, `scipy`,
`platformdirs` and `matplotlib` (the last only for the circular map), plus
**five** external tools on `PATH`: **BLAST+**, **Exonerate**, **HMMER**
(`hmmsearch`), **ARAGORN** and **tRNAscan-SE**.

> **tRNAscan-SE is required, not optional.** Since 3.0.0 the default
> `--trna-mode hybrid` takes intron-free tRNA ends from it, and the run stops
> before step 1 if it is not on `PATH`. `--trna-mode legacy` does not need it.

**Prerequisite:** a working `conda`. We recommend
[Miniforge](https://github.com/conda-forge/miniforge) (it defaults to the
conda-forge channel and avoids the Anaconda Terms-of-Service prompt noted below),
or [Miniconda](https://docs.conda.io/en/latest/miniconda.html).

### Recommended: install from Bioconda

The easiest way — conda pulls in `plastanno` together with every Python
dependency and external tool. No cloning, no `pip`:

```bash
conda config --set channel_priority strict   # recommended for bioconda
conda create -n plastanno -c conda-forge -c bioconda plastanno
conda activate plastanno

# REQUIRED before the first run: download the reference database (~266 MB; ~690 MB unpacked)
plastanno fetch-db
```

The Bioconda package pulls in tRNAscan-SE along with everything else, so there
is nothing extra to install.

> List `conda-forge` before `bioconda` so it keeps the higher priority — this is
> the channel order Bioconda requires; with `channel_priority strict` it also
> speeds up the solver and avoids mixing incompatible builds.
>
> If `conda create` stops with a `CondaToSNonInteractiveError` (Anaconda Terms of
> Service not accepted), it is coming from the `defaults` channel — use Miniforge,
> which has no `defaults` channel, or append `--override-channels` to this one
> command to exclude it.

> **Solve is slow or hangs at "Examining conflict"?** This happens on an older
> Anaconda/Miniconda `base` that still uses the classic solver and mixes in the
> `defaults` channel. Switch to the fast libmamba solver and exclude `defaults`:
>
> ```bash
> conda install -n base conda-libmamba-solver   # if not already present
> conda config --set solver libmamba
> conda config --set channel_priority strict
> conda create -n plastanno -c conda-forge -c bioconda --override-channels plastanno
> ```
>
> Or just use [Miniforge](https://github.com/conda-forge/miniforge), which ships
> the libmamba solver and the `mamba` front-end (`mamba create …`) by default.

### Upgrading an existing installation

Plastanno is an ordinary conda package, so upgrading is handled by conda — there
is no self-update command:

```bash
conda activate plastanno
conda update -c conda-forge -c bioconda plastanno     # to the newest release
# or pin an exact release:
conda install -c conda-forge -c bioconda plastanno=3.2.1
```

Check what you are actually running (report this when asking for support, and
when citing the tool in a paper):

```bash
plastanno --version
```

The ~266 MB reference database lives outside the environment (in your user data
directory), so it **survives an upgrade** and does not need re-downloading. Only
re-fetch it if a release note says the database itself changed:

```bash
plastanno fetch-db --force
```

> Installing on a shared/HPC Anaconda you do not own? If conda cannot write to
> its package cache (`Could not open lockfile … pkgs/cache/cache.lock`, or a solve
> that hangs indefinitely), point the cache at your own account — no `sudo`
> needed:
>
> ```bash
> export CONDA_PKGS_DIRS=$HOME/.conda/pkgs
> ```

### From source (developers / unreleased code)

Use this only to run a development checkout. Here `pip install .` is run **from
inside the cloned repository**, so the leading `git clone && cd` matters:

```bash
git clone https://github.com/maidinhvn/plastanno.git
cd plastanno

# create the environment (Python deps + all external tools) from environment.yml
conda env create -f environment.yml
conda activate plastanno

# install the `plastanno` command from this checkout
pip install .

# REQUIRED before the first run: download the reference database (~266 MB; ~690 MB unpacked)
plastanno fetch-db
```

`environment.yml` sets the channels and lists every dependency; it does not pin
versions.
- 3.1.0 was checked in fresh environments built from it and from the Bioconda recipe
  (Python 3.10 and 3.14). Both gave the same annotation as the development
  environment.
- **On an older Anaconda or Miniconda whose conda still uses the classic solver,
  `conda env create` can take about half an hour.** We measured 27 minutes, against
  about 2 with mamba.
- Use `mamba env create -f environment.yml` instead, or switch conda to the libmamba
  solver as shown above.

To build the environment by hand instead, the equivalent one-liner is:

```bash
conda create -n plastanno -c conda-forge -c bioconda \
    python=3.10 biopython pandas matplotlib platformdirs numpy scipy \
    blast exonerate hmmer aragorn trnascan-se
```

(Same channel-order / Terms-of-Service notes as above apply.) You can also skip
`pip install .` and run the tool directly from the checkout with
`python3 plastanno.py …` (see [Usage](#usage)).

`plastanno fetch-db` downloads the database into a platform data directory
(`~/.local/share/plastanno/database` on Linux). To install it elsewhere, set
`$PLASTANNO_DB` to a new or empty directory before `fetch-db`, and keep it set for
`plastanno run`, which reads the same variable. Running from a source checkout without
installing also works: use `python3 plastanno.py …` and `bash scripts/get_database.sh`
(which places the database under `./database`).

Then verify everything is found (modules, databases, external tools):

```bash
bash diagnose.sh
```

The Exonerate executable is resolved from `$PLASTANNO_EXONERATE`, then `PATH`,
then a built-in default — set `PLASTANNO_EXONERATE` if yours is elsewhere.

## Usage

> **Before running:** the reference database must be present — run
> `plastanno fetch-db` once (see [Databases](#databases)). Without it, annotation
> stops at the "Finding closest relatives" step with a BLAST database error.

```bash
# Annotate ONE genome (a single FASTA file) -> 9 files + a circular map
# (.png/.pdf/.svg) in out/
plastanno run genome.fasta --output out/

# Skip the map (e.g. for large batches / benchmarks)
plastanno run genome.fasta --output out/ --no-plot

# Annotate a WHOLE FOLDER: pass the DIRECTORY path (not a file, not a glob).
# `batch` scans that directory itself for every *.fasta and *.fa inside it.
plastanno batch genomes/ --output out/
```

> **Threads** are optional: `--threads N` sets how many CPU threads BLAST and HMMER use
> (default 4).

> **Note on `batch`:** the argument is a *directory*, e.g. `genomes/`. Do **not**
> pass a shell glob — `plastanno batch genomes/*.fasta` does not work, because the
> shell expands it to many paths while `batch` expects a single folder. Put the
> FASTA files in one directory and point `batch` at that directory; it picks up
> the `*.fasta` / `*.fa` files for you.

> Running from a source checkout without `pip install`? Use `python3 plastanno.py
> run …` (and `bash scripts/get_database.sh`) — the same commands work unchanged.

### Optional inputs

Both are off by default, so default output is unchanged:

```bash
# Overlay a closely-related annotated reference (GenBank): its per-gene proteins
# are tried first in Engine A, with automatic fallback to the built-in DB.
python3 plastanno.py run genome.fasta -o out/ --reference close_relative.gb

# Add tRNAscan-SE as an extra tRNA DETECTION source; contributes intronless
# tRNAs alongside ARAGORN/BLAST. This is separate from --trna-mode hybrid (the
# default), where tRNAscan-SE sets the BOUNDARIES of tRNA that were already
# found; that one changes no locus, this one can add loci.
python3 plastanno.py run genome.fasta -o out/ --trnascan
```

### Naming the organism (needed for GenBank submission)

Without `--organism`, the GenBank output carries the generic placeholder
`Viridiplantae` in `/organism`, `SOURCE`/`ORGANISM` and the `DEFINITION` line
(the run prints a reminder). That is fine for internal analysis, but it would
assign the wrong taxon in an NCBI submission, and downstream tools that read
`/organism` — for example CPJSdraw — will label every sample identically.

```bash
plastanno run DC1.fasta -o out/ --prefix DC1 --organism "Daucus carota"
```

The name is written consistently to `DEFINITION`, `SOURCE`, `ORGANISM`,
the source feature's `/organism`, and the circular-map title. The source feature
also carries `/mol_type="genomic DNA"` and `/organelle="plastid:chloroplast"`.

Use `--prefix` to give each sample a short, unique id: it becomes the GenBank
`LOCUS` name and the output filenames. The `LOCUS` line has room for 16 characters, so a longer name is
abbreviated there (`S_tuberosum` for `Solanum_tuberosum`); `ACCESSION` and `VERSION` hold the whole name.
It is also the sequence name in the `.tbl` and the `.fsa`. Without `--prefix`, `run` takes the name
of the FASTA file and `batch` the name in the FASTA header (the file names, when two headers are the
same). Spaces, accents and other signs that NCBI does not take are replaced, and a name of 50
characters or more is shortened, because `table2asn` writes no record for it.

### Submitting to GenBank

1. Run with `--organism`, and read the "Submission check" and "Genes needing review" sections of the
   `.report`. Correct or mark those genes in the `.tbl`.
2. Check the pair of files with `table2asn`, which finds the `.tbl` beside the `.fsa`. The template
   (`.sbt`) with your names and addresses comes from this
   [NCBI page](https://submit.ncbi.nlm.nih.gov/genbank/template/submission/):

```bash
table2asn -t template.sbt -i out/DC1.fsa -V vb -Z
```

3. Read the `.val` file (NCBI's messages; there is none when nothing is wrong) and the `.gbf` file (the
   record as it will look).
4. Submit. NCBI takes a chloroplast genome without its nuclear genome through the
   [GenBank portal](https://submit.ncbi.nlm.nih.gov/subs/genbank/) ("Eukaryote", then "any other
   feature"); its [guide](https://www.ncbi.nlm.nih.gov/genbank/organelle_submit/) has the steps. Upload the
   `.fsa` as the sequence and the `.tbl` as the "5-column tab-delimited feature table".
   The `.sqn` that `table2asn` makes is for large submissions by e-mail.

What Plastanno cannot know and the portal asks for: the authors, where and when the plant was collected
(`geo_loc_name`, as in `Japan: Kyoto`, and `collection_date`, as in `2023-05`; NCBI requires both), an
isolate or voucher number, and the sequencing technology. They can be typed in the portal, or be added to
the header of the `.fsa`: `[isolate=DC1] [geo_loc_name=Japan: Kyoto] [collection_date=2023-05]`.

Several genomes can go into one submission. Each has its own name, so the files are simply joined:

```bash
cat out/*/*.fsa > all.fsa
cat out/*/*.tbl > all.tbl
```

- Use the `.fsa`, not your own FASTA file. `table2asn` matches the sequence to the `.tbl` by name; when
  the names differ, it leaves out every gene and says nothing.
- The header of the `.fsa` says that the sequence is complete and circular. Change it if yours is not.
- The `.tbl` has no `locus_tag`. If NCBI gave you a prefix for this genome, add `--locus-tag-prefix ABC`:
  the genes are then numbered `ABC_0001`, `ABC_0002`, and so on.
- NCBI checks reading frames, not gene ends. A record without messages can still hold a wrong intron
  or start codon.

### Worked example

Two land-plant plastomes are bundled under [`example/`](example/) so you can try
the tool immediately (you still need the external tools and the full `database/`):

- `example/NC_053537.1.fasta` — *Gynostemma yixingense* (Cucurbitales)
- `example/NC_008325.1.fasta` — *Daucus carota* (carrot, Apiaceae)

```bash
# Annotate one of the examples (writes 10 files + a circular map)
python3 plastanno.py run example/NC_053537.1.fasta --output out_example/NC_053537.1

# ...or run the bundled script, which does a single run and a batch run
bash example/run_example.sh
```

`example/NC_053537.1.fasta` should yield ~129 genes; open
`out_example/NC_053537.1/NC_053537.1.report` for the categorised gene-group
summary, and `..._map.png` for the circular map.

### Outputs

| File | Contents |
|------|----------|
| `<acc>.gb` | GenBank with provenance in each `/note` |
| `<acc>.gff3` | GFF3 with confidence flags; one CDS line per exon, with phase |
| `<acc>.tbl` | NCBI 5-column feature table — the file `table2asn` needs to build a submission (`.sqn`); see [Submitting to GenBank](#submitting-to-genbank) |
| `<acc>.fsa` | the sequence for `table2asn`, under the same name as in the `.tbl`, with taxon, chloroplast, topology and genetic code in the header |
| `<acc>.faa` / `.ffn` / `.frn` | protein / CDS-nucleotide / RNA FASTA |
| `<acc>.report` | QC summary: IR boundaries, confidence distribution, a categorised functional gene table, and features flagged for review |
| `<acc>.provenance.json` | the command, input checksum, options and database used for the run |
| `<acc>.trna_alternatives.tsv` | the tRNA models of the other callers at loci where a different model was kept |
| `<acc>_map.png/.pdf/.svg` | circular plastome map with the name of every gene, sized for a journal page: about 170 mm wide, names in 7 pt (unless `--no-plot`) |

### Flags and review notes

Every CDS, tRNA and rRNA carries a flag. It is written in the feature's `/note` in the
`.gb`, and in the GFF3. From 3.3.0 it says how many of the 20 nearest published plastomes
that have the gene have its ends at the same places:

| Flag | Meaning |
|---|---|
| `HIGH` | every end is where at least 90 % of them have it |
| `MEDIUM` | an end is where 50 to 90 % have it, or fewer than five can tell |
| `NEEDS_REVIEW` | an end is where fewer than half have it, most of them have another number of exons, or the CDS would fail NCBI validation |

The confidence is the smallest of these shares. The note `[support]` names the end and says
where the others have it. A flag is about agreement: published records repeat each other's
mistakes, so a gene can be `HIGH` and wrong, or `NEEDS_REVIEW` and right.

Some ends lead to `MEDIUM` at most: the stop codon of a CDS, which follows from its reading
frame; the starts of *ndhB*, *psbC* and *ndhD*, which are known from experiments; an intron
that begins with GTGYG, as group II introns do, within three bases of the published one; and an
end of a tRNA or rRNA within three bases of the published one.

Other notes on a CDS:

| Marker | Meaning |
|---|---|
| `[submission]` | the CDS as written would fail NCBI validation (table2asn, genetic code 11), and must be fixed before GenBank accepts the record; the rest of the record is not affected. The note says why (no valid start codon, no stop codon, internal stop codons). |
| `[relatives]` | an end was moved to where the related plastomes have it, or the gene was found or built again from their gene ends |
| `[3' completed]` | the pipeline trimmed the CDS back to its first in-frame stop, or extended it to the next one |
| `[start moved]` | the pipeline moved a start that was not a start codon to the best-supported start nearby |
| `[IR search]` | the gene was found by searching the inverted repeats or the whole genome, because its usual region gave no complete hit |

- A repaired CDS is flagged like any other, by the ends it has now.
- The `.report` lists the CDS to look at in its "Submission check" section.
- Partial CDS and the RNA-editing exception are exempt from the check, as they are
  for the validator.
- The RNA-editing exception is written for a CDS that starts at ACG, which editing turns
  into AUG: `/exception="RNA editing"` in the `.gb`, `transl_except` in the `.tbl`. A GTG
  start is valid as it stands and gets neither. 3.1.0 wrote them on GTG starts too; for
  files made with it, see the [3.1.1 changelog entry](CHANGELOG.md).

### Related plastomes

From 3.3.0, the package holds a table of the gene ends in 4,400 published plastomes, one to
three species of each genus (`plastanno/data/gene_ends.npz`, 2.7 MB; made by
`scripts/build/build_gene_ends.py`). For every gene end it has the 36 bases around it. The
nearest plastomes are those whose bases around all gene ends are most like those of the sample.

They are used for the flags, and for three corrections at the end of the run: an end is moved, a
CDS with another number of exons is placed again, a CDS that was not found is looked for. Each needs
at least five relatives and 80 % of them (90 % for an rRNA), and a CDS must have a start codon, a
stop codon and an open frame afterwards. Published introns that are a base or two off the GTGYG
motif are not followed, nor are published ends of tRNA genes. The `.report` lists every change.
None of the three is done in lycophytes, of which the table has only ten.

**Ferns and hornworts.** RNA editing changes U to C there, so a gene may have stop codons in the
genome that are not in its RNA. When most of the nearest plastomes have such genes, stop codons are
read through where the relatives agree on the ends of the gene. The CDS is then written
with `/exception="RNA editing"`, and in the `.tbl` with one `transl_except` for each codon. This is
an inference from related plastomes. RNA of the sample itself is not used.

### ndhB and psbC start later than in most GenBank records

From 3.2.2, two genes begin where experiments found translation to begin, not where most
records put the start:

| Gene | Start | Evidence |
|---|---|---|
| ndhB | the second ATG (MKAFHLLLF), 54 bases after the first | ribosome profiling of maize and *Arabidopsis* (reads of public data sets): no ribosome between the two ATGs |
| psbC | GTG (VETLFNG), 36 bases after the ATG | translation in tobacco chloroplast extract ([Kuroda et al. 2007](https://doi.org/10.1093/pcp/pcm097)) |

The reading frame and the rest of the protein are the same. A comparison with GenBank records
will show these two genes as different at the 5' end. The `/note` of each says how far the start
was moved.

## Databases

`database/` holds the reference data the engines use: genus-representative BLAST
databases, per-gene reference proteins, profile HMMs, a taxonomically tiered tRNA
database, an intron-exon database, full-length rRNA databases, a per-gene exon
panel and length templates, and `gene_catalog.json`.

**The large reference databases (~266 MB compressed download, ~690 MB once
extracted) are not in this Git repository** —
GitHub's per-file size limit makes them unsuitable for version control. Only the
small runtime files (`gene_catalog.json`, `boundary_db/`, `exon_templates.json`, `gene_ends.npz`)
are tracked. To run the tool after cloning, obtain the full `database/` in one of
three ways:

1. **Automatic (recommended):** run
   ```bash
   bash scripts/get_database.sh
   ```
   which downloads the archive from Zenodo, verifies its checksum, and unpacks it
   into `database/`.
2. **Manual:** download `plastanno-database.tar.gz` from Zenodo
   ([doi.org/10.5281/zenodo.20807994](https://doi.org/10.5281/zenodo.20807994))
   and `tar xzf plastanno-database.tar.gz` so its contents sit in `database/`.
3. **Rebuild:** `python3 scripts/build/build_all.py` (see that script's header
   for inputs).

The release tarball on GitHub holds the source code only. The database is always
fetched separately, as above.

## Benchmarking

These two scripts compare a prediction with reference GenBank files gene by gene. A
true positive is a name match, both ends within ±tol bp and sequence similarity
above a threshold. With the default ±60 bp a call one base off counts as exact, so
the aggregate script also reports the same F1 at exact coordinates; the gap
between the two is the boundary error. Neither is a published accuracy figure (see
Performance).

```bash
# Score one predicted .gb against a reference .gb
python3 scripts/benchmark/benchmark_gene_by_gene.py reference.gb predicted.gb --tol 60 --sim 0.6

# Aggregate F1 over a development sample, at ±60 bp and at exact coordinates
python3 scripts/benchmark/multi_genome_bench.py --n 120 --workers 16
```

## Performance

**No overall accuracy figure is quoted here**, and no comparison against another
tool — those are the two claims withdrawn in the introduction. The design targets
carried over from the predecessor tool are CDS Sn > 92% / Pr > 95%, rRNA
Sn/Pr > 97%, tRNA Sn > 88% / Pr > 90%.

`plastanno run --help` does quote numbers, and they stand. They are a different
kind of measurement: each compares two modes of *this* tool on the same genomes
(for example `--intron-mode`, exact tRNA coordinates 13.0% → 55.1% over 5,178
loci in 645 plastomes, 0 loci made worse), so the comparison is internal and
paired. None of them comes from the contaminated held-out set, and none ranks
Plastanno against another tool. What needs the independent review is the overall
figure and the cross-tool comparison, not these.

**Runtime.** One genome takes about 45 to 50 s with two threads (median of 718 angiosperm
plastomes, 16 at a time on a shared server); 3.1.0 took about 180 s in the same setting.
tRNAscan-SE now reads only the surroundings of the tRNAs that were found, and the
Exonerate searches of different genes run side by side when `--threads` is above 1.
For many genomes, running several at a time still gains more than adding threads to one.

## Citation

If you use Plastanno, please cite both of these, archived on Zenodo:
- **The software:** [doi.org/10.5281/zenodo.23073714](https://doi.org/10.5281/zenodo.23073714).
  This DOI covers all versions. Each version also has its own:
  [10.5281/zenodo.25741204](https://doi.org/10.5281/zenodo.25741204) for 3.3.0,
  [10.5281/zenodo.25672845](https://doi.org/10.5281/zenodo.25672845) for 3.2.1,
  [10.5281/zenodo.25654372](https://doi.org/10.5281/zenodo.25654372) for 3.2.0,
  [10.5281/zenodo.25602153](https://doi.org/10.5281/zenodo.25602153) for 3.1.2,
  [10.5281/zenodo.25588851](https://doi.org/10.5281/zenodo.25588851) for 3.1.1 and
  [10.5281/zenodo.23073715](https://doi.org/10.5281/zenodo.23073715) for 3.1.0. GitHub's
  "Cite this repository" reads `CITATION.cff`.
- **The reference-database archive:**
  [doi.org/10.5281/zenodo.20807994](https://doi.org/10.5281/zenodo.20807994).

A manuscript describing the tool is in preparation.

## License

See [LICENSE](LICENSE).
