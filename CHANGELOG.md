# Changelog

All notable changes to Plastanno. Changes are developed and checked on development
genomes (`splits/dev_set.txt`), each against a criterion fixed before the run, and
genomes set aside for the final evaluation are kept out of that work. The reference
databases were, however, built before the evaluation split
(`docs/DATABASE_PROVENANCE.md`). That is why the held-out figures quoted with 3.0.0
were withdrawn, and why no overall accuracy figure is quoted from 3.0.1 on. Figures
in older entries were measured as each entry states, and are kept as a record.

## [3.3.0] — 2026-12-29

Gene ends are compared with those of related plastomes, at the end of the run. This changes the flags of all genes, the
annotation of ferns and hornworts greatly, and that of other plants a little. Includes everything under 3.2.2, which was
not released by itself. The reference database is that of 3.2.1 (no `fetch-db` needed); the new table of gene ends
(2.7 MB) is in the package.

This step alone, against GenBank records (a gene counts when all its exon ends and its strand are the same), without it
and with it:

| Plastomes | CDS | rRNA |
|---|---|---|
| 718 flowering plants | 87.7 to 87.8 % | 86.0 to 86.1 % |
| 100 ferns | 58.7 to 78.9 % | 85.1 to 87.8 % |
| 85 gymnosperms | 79.4 to 80.7 % | 44.3 to 55.9 % |
| 42 bryophytes | 81.0 to 83.9 % | 62.3 to 63.5 % |

(Corrected after the release: 11 cycads had been counted as bryophytes. The entry said 74 gymnosperms, CDS 79.9 to 80.9 %, rRNA
39.1 to 54.1 %, and 53 bryophytes, CDS 80.1 to 82.8 %, rRNA 62.3 to 63.3 %. The software is not affected.)

tRNA is unchanged. In the three groups after the first, the species itself was left out of the table. Of the CDS flagged HIGH in
the 718, 96.9 % are as in GenBank (88.3 % before), of those flagged MEDIUM 73.5 %, of those flagged NEEDS_REVIEW 44.6 %. HIGH now holds
20 % of the CDS that differ, and held 72 %. The ends and the flags follow published records, so these figures measure
agreement with them, not correctness. The run takes 3 to 4 % longer (12 genomes).

### Changed

- **The flags now say how many related plastomes have the same gene ends.** Before, they followed a score that was set
  before the ends were refined and that said nothing about them: a HIGH gene was as in GenBank no more often than a
  MEDIUM one. The confidence in the output is now the smallest share of related plastomes at an end of the gene, and the note
  `[support]` says which end and where the others have it.
- **A CDS that the run repaired** (3' end completed, start moved) is no longer NEEDS_REVIEW for that alone. It is flagged
  by its ends, like any other.
- **The section "Top relatives" of the `.report` is now "Nearest published plastomes",** with names and families. It is
  taken from the bases around all gene ends. Before, it was the longest BLAST match, without a name.
- The map shows the inverted repeat that the run found, instead of searching it again.

### Added

- **Stop codons that RNA editing removes** are read through in ferns and hornworts, where about one in five published
  CDS has one. Earlier versions cut or shifted these genes. They are written with
  `/exception="RNA editing"`, and in the `.tbl` with a `transl_except` for each codon.
- **An end is moved, a CDS with a wrong number of exons placed again, and a missing CDS added** where nearly all related
  plastomes agree and the gene remains sound (notes `[relatives]`, and a list in the `.report`). psaM and ycf12, which
  the reference database lacks, are found this way. ndhB, psbC and ndhD keep the starts known from experiments, introns keep
  the GTGYG motif, and tRNA genes are not touched. **Not in lycophytes:** the table has only ten of them, and with it two
  rRNA genes of *Selaginella* got worse, so their gene ends stay as the engines and rules set them.

- **The README describes the present way to GenBank.** A chloroplast genome without its nuclear genome goes through NCBI's web
  portal, which takes the `.fsa` and the `.tbl` as they are. The files of several genomes can be joined for one submission.

### Fixed

- **The inverted repeat was cut short when the file begins or ends inside it.** It is now followed over position 1. In the
  same step, a repeat of which BLAST reports both copies as one stretch is divided (3 of 1,739 plastomes).
- **Some genes were missing because they lie outside their usual region:** rpl2 in 41 of 1,705 development genomes, ndhB in
  17, among them *Rhododendron*. A gene that is not found in its usual region is now looked for in the whole genome.
- **An rRNA could be written on the wrong strand** when the best reference sequence was annotated on the wrong strand
  (1 of 1,705 development genomes). The strand most references have is taken.
- **Without `--organism`** the map wrote the accession partly in italics, as if it were a name.
- **In the middle of the map** stand the species and the length only. The name of the sample, often the species once more, is that
  of the file; it stands there when no `--organism` is given. "var." and "subsp." are upright.
- **Two genomes could get the same name.** `Solanum tuberosum.fasta` and `Solanum melongena.fasta` were both called
  `Solanum`, and in one output folder the second overwrote the first. `batch` gave one name to all files with the same FASTA
  header. Spaces and accents are now replaced, and `batch` takes the file names when two headers are the same.
- **The `LOCUS` line of the `.gb`** has room for 16 characters. A longer name was cut and closed with four characters computed
  from it (`Solanum_tub_070d`). A name that begins with the species is now abbreviated (`S_tuberosum`).
- **A name of 50 characters or more** is shortened. `table2asn` writes no record for it.

## [3.2.2] — not released by itself, part of 3.3.0

Three start codons and the start of some 23S rRNA are corrected, rps12 is no longer lost, and the files for a
GenBank submission can be used as they are. No other gene changes, and the reference database is that of 3.2.1 (no
`fetch-db` needed after upgrading).

### Fixed

- **ndhB began 54 bases too early** in nearly every genome, as in most GenBank records. It now begins at the second
  ATG (MKAFHLLLF). In ribosome profiling reads of maize and Arabidopsis no ribosome lies between the
  two ATGs, and thousands lie behind the second.
- **psbC began 36 bases too early,** at an ATG. It now begins at the GTG where translation starts in tobacco
  chloroplast extract (Kuroda et al. 2007, doi 10.1093/pcp/pcm097).
- **rps18 of many grasses lacked its first 64 to 66 amino acids,** the repeats at the head of the protein.
  In maize ribosomes cover this part of the gene.
- **rps12 was missing in some genomes, and only the text on the screen said so.** The gene was put together from a call
  of its short first exon; without one it was dropped. This happened in 57 of 1,705 development genomes: 19 land plants
  and 38 green algae, whose rps12 is one uninterrupted gene. The parts are now also located directly, by the residues
  that all plants share, and 49 of the 57 genomes get their rps12. If pieces are found but do not make a gene, the
  `.report` now says so and gives the places.
- **The 23S rRNA of primroses and kiwifruits began about 155 bases too early** (Primulaceae, Actinidiaceae; 17 of 1,705
  development genomes). Two of the 3,000 reference sequences are annotated that way in one of their two copies.
  They are no longer used.
- **`table2asn` could leave out every gene without a message.** It matches the sequence to the `.tbl` by name, and the
  user's FASTA file often has another name than the output. The run now also writes `<name>.fsa`, the
  sequence under the name used in the `.tbl`, with the taxon, topology and genetic code in its header.
- **The `.tbl` held text that does not belong in a public record:** the note "low-confidence prediction; requires
  review", and `locus_tag` values with the invented prefix PLAS. Both are gone. Genes to review are listed in the
  `.report`, as before. In a `.tbl` made with an earlier version, delete the note and put your own prefix in place of PLAS.

**Agreement with GenBank is lower** for ndhB and psbC than with 3.2.1, because most records have the earlier start.

### Added

- `plastanno run --locus-tag-prefix ABC` numbers the genes in the `.tbl` ABC_0001, ABC_0002, and so on, for
  users to whom NCBI gave a prefix.
- README: how to go from the output to a GenBank submission.

## [3.2.1] — 2026-12-27

A correction release. The whole program was reviewed on 838 development genomes: every output was
checked against rules that any annotation must satisfy, ten genomes were given in five
equivalent forms, each external program was made to fail, and every option was run. A hundred
development genomes of other plant groups were added at the end, and a second review ran 987 further ones. Most of the faults
listed here were already in 3.1.0. The commands, the options and the reference database are unchanged.

### Fixed

- **A FASTA file in lower case gave a wrong annotation.** petB, petD, rpl16 and rps12 lost an exon,
  and some long genes were cut. The sequence is now read in upper case.
- **A search program that failed went unnoticed.** When hmmsearch or Exonerate stopped with an error,
  the genome was annotated without its results and the run ended with "Done". Any such failure now
  stops the run with a message that names the program.
- **Genes written twice.** About three genomes in ten had a second psbM, petL, psaI, petN or psbI, a chance match
  far from the gene.
- **trnK-UUU was missed when its intron is long** (17 of 718 genomes). It is now found by its exons.
- **tRNAs with an intron where there is none** (trnS-UGA, trnD-GUC and others, mostly inside ndhF) are
  no longer written. Some of them hid the true trnL-UAA or trnR-UCU.
- **trnG-UCC was on the wrong strand in about one genome in forty.** This fault came with 3.2.0.
- **trnL-UAA of ferns had its exons in the wrong place** (15 of 30 genomes), and trnK-UUU of two mosses. This
  fault also came with 3.2.0: the junction was moved to a chance match when the anticodon is completed by RNA editing.
- **ndhB begins after an early stop codon** where its third codon has become one, as in GenBank.
- **infA without an open reading frame is written as a pseudogene,** not as a CDS. So is a broken
  copy of a gene that has an intact copy elsewhere.
- **Fragments of 50 to 200 bp of rrn16 and rrn23** beside the complete genes are no longer written, and an
  rRNA gene that crosses position 1 is one gene instead of two.
- **The report** counts pseudogenes apart from CDS, gives the running time (it was always 0.0 s) and
  gives the regions in 1-based positions, like the genes. The screen no longer shows a negative length
  for a region that crosses position 1.
- A file with several sequences, or none, and a `--reference` file without annotation are refused with a clear
  message. With `--reference`, psbN of the given genome is used; it was ignored.
- `plastanno batch` also reads `.fna` and `.fas` files.
- **A gene could be lost to a fragment of itself.** When a reference protein in the database is cut short, its
  short alignment matched better than the alignment of the whole gene, which was dropped; the length filter
  then removed the fragment. rpoB was missing from many ferns and rpoC2 from many gymnosperms.
- **rps12 was missing in genomes without an inverted repeat** when its three exons lie on one strand (many gymnosperms,
  some legumes), and in a few genomes whose repeat has moved. Where rps12 has lost its second intron, a false
  third exon of 9 to 24 bp was written; exons 2 and 3 are now one.
- **Grasses had a third rpl23.** The remnant between rbcL and psaI was written as a CDS in 33 of 60 grass
  genomes. A copy without a start codon outside the inverted repeat is now marked as a pseudogene when another
  copy of the gene is intact.
- **Two runs on the same genome could differ.** Exonerate gives alignments of equal score in a changing order,
  and rps12 followed it where its exons occur a third time. The order is now fixed.
- **An incomplete database went unnoticed.** With a part missing, the run ended with "Done" and without the
  rRNA, or with some CDS or tRNA fewer. The run now stops and says how to fetch the database again.
- **An intron was written into accD or rpl22,** which have none, in about one genome in forty, where these genes
  carry an insertion.
- **chlB or chlN written twice at the same place** in plants without flowers. Each is written once.
- **A copy of an rRNA gene that is cut short** beside a complete one is marked as a pseudogene, and an rrn5 or rrn4.5
  no longer takes in a chance match near it.
- **A wrong input file is named as such:** a compressed file, a GenBank file, a folder, a protein or a file with
  letters that are not DNA gives one clear line instead of a program error. A file saved with a byte-order mark is read.
- The report and the provenance file give the version of Plastanno. The run says when the sequence name in
  the `.tbl` differs from the header of the FASTA file, which `table2asn` does not accept.

### Known limitations

Those of 3.2.0 remain.

- Plastanno is built and checked mainly on flowering plants. On 147 development genomes of ferns,
  gymnosperms, bryophytes and lycophytes it found 96% of the GenBank CDS and gave the same ends at
  71%. Most often missing: rpoC2 in gymnosperms, ycf2 and ndhA in ferns, and everywhere psaM and ycf12, for which the
  database has no reference. An inverted repeat shorter than 10 kb, as in many mosses, is not recognised.
- The CDS that GenBank does not have are about one per genome in flowering plants (1.13 on 800 development genomes). About
  a third of them are complete genes that related species have in GenBank; the others need a look.
- infA without an open reading frame and broken second copies are marked as pseudogenes in flowering
  plants only. In ferns and lycophytes RNA editing can remove a stop codon, and most such genes are real.
- A gene other than infA whose only copy is broken keeps its CDS and the flag NEEDS_REVIEW: such a call
  is as often a misplaced end as a pseudogene.
- A gene with an intron that is cut by position 1 may lose an exon. Give the genome from the start of the
  large single-copy region.
- The added checks and searches take about 5 to 10% more time than 3.2.0.

## [3.2.0] — 2026-12-26

Faster, and more exact ends for tRNA, rRNA and CDS. The commands, the options and the
reference database are those of 3.1.2 (no `fetch-db` needed after upgrading). This version
includes the corrections listed under 3.1.3, which was not released on its own.

How it was checked: each change was measured on development genomes, and the whole program
was then run on the 718 angiosperm plastomes on which 3.1.0 had been evaluated, against
criteria fixed before the run. One criterion failed: a rule for the starts of rpoC2 and accD
made both genes worse, and it was removed; the final code was then run on all 718 again.
Those 718 genomes guided this version, so they say
nothing about its accuracy on new ones.

### Changed

- **About four times faster:** a median of 44 to 51 s per genome (four runs over the 718)
  instead of 182 s, with the same memory. tRNAscan-SE used to read the whole genome twice; it now reads only the 100 bp around
  each tRNA already found. The Exonerate searches of different genes run side by side when
  `--threads` is above 1.

### Fixed

- **trnI-GAU and trnV-UAC: the intron is placed so that the anticodon stem can fold.** The
  same sequence used to be split differently from genome to genome. GenBank records are divided
  on this junction, so an older record may differ from Plastanno by a few bases here.
- **trnH-GUG includes the G at position −1,** which is encoded in the gene and stays in the
  mature tRNA (Burkard and Söll 1988, J Biol Chem 263:9578).
- **rrn16 and rrn4.5 begin and end on their conserved bases,** and no longer where the
  alignment with one reference stopped.
- **The two copies of a tRNA in the inverted repeat always have the same length.**
- **trnG-UCC has both exons.** In about one genome in ten it was called as one piece on the wrong
  strand, because one record of the reference set holds its reverse complement.
- **rps12: exon 2 is no longer cut short in grasses,** where both ends lacked 6 bp, nor 18 bp too
  long at the start in some Gentianales and legumes. Reference proteins with residues lost or added
  at the junction of exons 1 and 2 are not used, and the donor GTGYG is preferred.
- **Start codons of CDS.** A first codon that cannot start the gene (TTT, AAA,
  ATT...) is replaced by the nearest ATG in frame, or ACG in rpl2; this mostly concerns rpl22, rpl2, ndhA and
  ndhB, and also infA, ycf4 and rps18.
  In ycf1, a GTG or ACG start gives way to an ATG up to ten codons further on. petN starts at the
  ATG of its conserved MDIVSLAW, not two or three codons before it. NCBI's
  validator rejected 517 CDS of the 718 genomes with 3.1.0, and 428 with this version.

### Known limitations

Those of 3.1.0 remain. In ferns and other non-angiosperms, start codons are still the weakest
part: check the CDS that are flagged.

## [3.1.3] — 2026-12-25 (not released; part of 3.2.0)

Exon boundaries of ycf3 and petB, and false introns in petB, petD and rpl16. The other
genes, the commands, the options and the reference database are those of 3.1.2 (no
`fetch-db` needed after upgrading).

How it was checked: on 1,000 development genomes that had not been used to make the
change. The protein equals the one in GenBank at 768 of 989 ycf3 loci (599 with 3.1.2) and
774 of 992 petB loci (687 with 3.1.2), and no locus that agreed before was lost. On 100 of
them the whole program was run with both versions, and no other gene differed. The criteria
were fixed before the run; one of them, on the test script itself, was met only after the
script had been corrected.

### Fixed

- **ycf3: the first intron was placed two bases downstream of its conserved ends** in most
  genomes. The protein stayed the same in most of them; in the others it had one residue
  too many, or five or six too few. The alignment had placed the intron correctly. The
  refinement step then moved it, because some of its reference exons, and the table of
  expected exon lengths, carried the shift. They are replaced, and ycf3 now keeps the start
  and stop it came in with, as rpl2 does.
- **petB: the first exon had 8 bp instead of 6 in some genomes,** among them all 67 Rosaceae
  and all 8 Urticaceae tested. In most of these the protein lacked one residue, the lysine
  of MSKIYDW. When the short first exon of petB, petD or rpl16 is recovered, an intron with
  the conserved ends of group II introns (GTGYG...AY) is now preferred.
- **petB, petD and rpl16 without an intron no longer get a false one.** This concerns some
  algae and a few flowering plants.

The flags did not warn of these errors: almost all of the wrong calls were HIGH or
MEDIUM. **If you have annotations made with an earlier version, run the genome again, or
check ycf3 and petB.**

### Known limitations

Those of 3.1.0 remain.

## [3.1.2] — 2026-12-24

A new circular map. The annotation is that of 3.1.1: the same commands, options and
reference database (no `fetch-db` needed after upgrading), and the same genes,
coordinates, sequences and flags.

How it was checked: against criteria fixed before the run, the map was drawn for
84 development genomes and read back from its file, and the annotation files of 12
development genomes were compared with those of 3.1.1.

### Changed

- **The circular map is drawn for print.**
  - It fits a journal page, about 170 mm wide, with gene names in 7 pt that do not touch
    each other. Earlier maps were 15 inches wide, so their names shrank to about 4 pt on
    such a page. A genome with more genes than fit gets a larger circle and page.
  - The colours of the gene classes are easy to tell apart, also for colour-blind readers.
    "Other genes" and the inverted repeat used to have almost the same orange.
  - The ring is now grey, and the exons of a gene are joined by a thin line.
  - The `.png` has 600 dpi (it had 300).
- A genome without an inverted repeat gets a plain ring.

### Fixed

Map only; the annotation files were right.

- **The trans-spliced rps12 is drawn on the correct strands.** Its exons on the plus
  strand used to be drawn on the inside of the ring, with the minus strand.
- **The ring is right when position 1 of the sequence lies in the small single-copy
  region.** The inverted repeats used to be drawn around almost the whole circle.
- **`--ir` of the stand-alone map script gives the size of every region.** It used to
  report a large single-copy region of 0 bp.

### Known limitations

Those of 3.1.0 remain.

## [3.1.1] — 2026-12-24

A bug-fix release: the same commands, options and reference database (no `fetch-db`
needed after upgrading). It removes RNA-editing exceptions that 3.1.0 wrote by mistake;
genes, coordinates, sequences and flags stay the same.

How it was checked: on 60 development genomes, against criteria fixed before the run,
the output was the same as that of 3.1.0 except for the mistaken exceptions.

### Fixed

- **RNA-editing exceptions are no longer written on GTG starts.**
  - 3.1.0 wrote `/exception="RNA editing"` in the `.gb`, and `transl_except` in the
    `.tbl`, on every CDS that starts at one of the gene's special start codons. That is
    right for ACG, which RNA editing turns into AUG (ndhD, psbL, rpl2, ycf1). It is wrong
    for GTG (mostly rps19 and ycf1, also rps12 and ndhD), an initiation codon of genetic
    code 11 that needs no editing.
  - NCBI's validator accepts a GTG start with or without the exception, so it did not
    report the mistake.
  - **For files made with 3.1.0,** run the genome again, or delete the exception of each
    CDS that starts at GTG: the `/exception` line in the `.gb` and the `transl_except`
    line in the `.tbl`. Keep those of CDS that start at ACG.
- **`fetch-db` installs the database into `$PLASTANNO_DB` when it is set.** It used to
  ignore the variable, while `plastanno run` looked only there and did not find the
  database. It refuses a directory that holds other files, because it replaces the whole
  directory.
- **A genome whose inverted-repeat search takes longer than 300 s no longer stops the
  run.** This happens on some large AT-rich plastomes (*Cypripedium*, over 200 kb).
  - The search is tried once more with a longer word size, which finds the repeat there
    in seconds.
  - If that also runs out of time, the genome is annotated as single-copy, and the
    `.report` says that the search was not completed.
  - Genomes whose first search finishes keep their result.

### Known limitations

Those of 3.1.0 remain.

## [3.1.0] — 2026-10-01

A minor release: the same commands, options and reference database (no `fetch-db`
needed after upgrading), with new behaviour that changes annotations. A CDS that
would fail NCBI validation is now flagged, with the reason, so it can be fixed before
submission. A truncated 3' end is completed and a short read-through trimmed. A start
that is not a start codon is moved to the best-supported one nearby. A gene whose
catalog region gives no usable hit is also searched in the inverted repeats. The exon
panel now covers rpl2.

**Every repair is marked in the CDS's note and keeps the CDS NEEDS_REVIEW.** More CDS
are flagged for review than in 3.0.1, by design: a repair makes an ORF valid, but it
does not prove the gene model right.

How it was checked:
- Each change was validated on development genomes against a criterion fixed before
  the run.
- The release as a whole was checked against 3.0.1 on 200 development genomes not used
  before: angiosperms, non-angiosperms, orchids and ndh-less plastomes. It passed every
  locked criterion but one, which was accepted with its reason (see Known
  limitations).
- Fresh environments were built from `environment.yml` and from the bioconda recipe
  (Python 3.10 and 3.14). On the genomes checked, they gave the same annotation as the
  development environment.
- Measured accuracy will be published with the manuscript.

### Added

- **A submission check.** Each CDS, as the writers will write it, goes through
  table2asn's three CDS checks for genetic code 11: a valid start codon, a stop
  codon, no internal stop codon.
  - The RNA-editing exception and partial CDS are exempt, exactly as they are for the
    validator.
  - A failing CDS becomes NEEDS_REVIEW with a `[submission]` note naming the problem
    and the flag it had.
  - The `.report` lists every such CDS in a new "Submission check" section.
  - Flags and notes only: no coordinate, feature or confidence changes.
- **3' ends are completed and read-throughs trimmed.** The terminal-stop step used to
  look only 3 codons ahead, within a length guard. It now:
  - trims a CDS back to its first in-frame stop when that stop lies within its last 5
    codons;
  - takes a stop within 3 codons silently, within the old length guard, as 3.0.1 did;
  - otherwise completes a CDS with no internal stop to the first in-frame stop within
    100 codons, reading round the origin.

  Trims and completions carry a `[3' completed]` note.
- **A start that is not a start codon is moved.**
  - When a CDS starts on a codon that is neither a table-11 initiation codon nor one of
    the gene's special start codons, a last pass looks up to 10 codons either way for
    ATG or one of those codons.
  - It never crosses an in-frame stop and stays inside the first exon.
  - It takes the start the reference proteins' N-termini support best.
  - Starts that are valid but differ from a reference are not touched.
  - A moved CDS carries a `[start moved]` note.
- **A gene is searched in the inverted repeats when its catalog region gives no usable
  hit.**
  - Where the IR has expanded over most of the SSC, the SSC genes sit in the IR
    copies. ndhA, the SSC gene with an intron, was then lost whole.
  - When no hit in the catalog region reaches 0.6× the gene's expected length, Engine A
    also searches IRb and IRa, and the IR hits replace the region hits they overlap.
  - Such a CDS carries an `[IR search]` note.
- **rpl2 is in the exon panel.** Exonerate starts rpl2's exon 2 one codon late against
  almost every reference. The panel gains four rpl2 references, and the rpl2 exon
  template takes their exon lengths. rpl2 is marked `keep_ends`: the panel moves its
  junction and leaves its 5' and 3' ends to the start-codon and terminal-stop passes,
  because many lineages start rpl2 on an edited ACG.
- **A warning when the exon panel cannot be searched.** A missing or unreadable panel
  database used to skip junction refinement for every panel gene in silence. The first
  failure now prints one WARNING naming the cause.
- `submission_check` keeps every CDS with a `[3' completed]`, `[start moved]` or
  `[IR search]` note NEEDS_REVIEW, whatever its ORF. The `.report` lists these CDS
  apart from those that would fail validation.
- **Eight new test files, 181 checks:**
  - `test_submission_check.py`;
  - `test_terminal_stop.py`;
  - `test_start_rescue.py`;
  - `test_ir_fallback_search.py`;
  - `test_panel_keep_ends.py`;
  - `test_panel_warning.py`;
  - `test_renamed_gene_profile.py`;
  - `test_synonym_lookups.py`, which checks the reference-protein files only when the
    downloaded database is present.

### Changed

- **The tool is called Plastanno.** "v2" is dropped from its name, which it had
  outlived: the version is 3.x. The README title, `--help`, the database builder, the
  report header and the DEFINITION line written when no organism is given now say
  "Plastanno".
- **More CDS are flagged NEEDS_REVIEW**, by design: the repairs above and the
  submission check each keep a CDS under review.

### Fixed

- **psbN's reference proteins were not found after the rename.**
  - Step 6 renames pbf1 to psbN before anything else, but the protein database keeps
    psbN's proteins in `pbf1.fasta`.
  - So from 3.0.1 on, no psbN was ORF-completed, and a psbN call a few codons short of
    its stop stayed short.
  - The lookup now falls back to the file of a name that `SYNONYMS` maps to the gene.
  - A test walks every renamed gene's lookups: proteins, catalog, special start codons,
    exon panel and templates.
- **The README did not say which F1 the benchmark scripts report.** With the default
  ±60 bp, a call one base off counts as exact. The aggregate script also reports the
  F1 at exact coordinates. Neither is a published accuracy figure.

### Known limitations

- A pseudogene can be written as a CDS instead of a pseudogene. The CDS carries
  NEEDS_REVIEW and a `[submission]` note that names the defect (frameshifts, internal
  stop codons, no stop codon). The search in the inverted repeat can add such a CDS
  for a gene whose catalog region gave no usable hit.
- In some genomes outside the flowering plants, chlB or chlN is written twice at the
  same coordinates (also in 3.0.1). NCBI's validator reports it as a duplicate
  feature, a warning.
- In ferns, the start-codon repair can move an ACG start, which RNA editing turns
  into a real start, to a downstream ATG. The CDS keeps a `[start moved]` note and
  NEEDS_REVIEW.
- In Cycadaceae, a spurious psbM fragment can end up on the same coordinates as psbZ.
  It is flagged NEEDS_REVIEW.

## [3.0.1] — 2026-09-29

A patch release: the same commands and options, and the same reference database
(no `fetch-db` needed after upgrading), but annotations change where 3.0.0 was
wrong or incomplete. Gene names follow the majority usage in GenBank plastomes;
every CDS carries its protein name as `/product`; and a gene the pooled rule used
to drop -- most often ndhA -- is rescued. Each change was validated on development
genomes against a criterion fixed before the run; the locus rescue on 60 genomes
not used before.

### Fixed

- **The pooled rule could drop a whole gene** when the call it kept was a
  fragment: the selector's length filter then deleted it, although the other
  engine had a complete call. ndhA was the gene most often lost this way. The
  discarded call is now kept aside and tried if the kept one did not survive,
  in a probe of the real selector that must return every other feature
  unchanged; after the final QC, a rescued call flagged NEEDS_REVIEW or
  containing an in-frame stop is withdrawn. It was validated on development
  genomes not used before, against a criterion fixed in advance: no feature
  was lost or moved. Measured accuracy will be published with the manuscript,
  after the independent review of the scorer and protocol.
- **Two tests failed wherever the database was not unpacked in the working
  directory.** `test_ir_lacking_genome.py` and `test_relatives_ordering.py` passed
  the literal path `database/protein_db`, so in a fresh clone, a worktree, or after
  `plastanno fetch-db` (which installs under the user data directory) the first
  failed a check and the second skipped everything -- and told the user to run
  the very command that could not help. Both now find the database as the tool
  does, through `plastanno.paths.db_root()`.
- **The start-up banner said "Plastanno v2.0".** It now prints the installed
  version.
- **A CDS carried its gene symbol as /product.** Every CDS but rps12 was
  written as, for example, `/product="psbA"` rather than "photosystem II
  protein D1", in the `.gb`, the `.gff3` and the `.tbl` meant for NCBI
  submission, in every release since the first. GenBank records almost never
  use the bare symbol. The catalog held the protein names all along, but
  nothing read them. Each CDS now takes its protein name from the catalog
  once, before any writer runs, so the three formats cannot disagree; a
  product already set is kept. The catalog's chlN name is corrected from
  "photochlorophyllide" to "protochlorophyllide reductase ChlN subunit". tRNA
  and rRNA products were already correct and are unchanged.
- **The 3.0.0 entry miscounted its own test suite.** It said "Thirteen test
  files, 206 checks, none needing an external dataset". The tag has fourteen
  files and 365 checks, and one of them, `test_relatives_ordering.py`, does need
  the downloaded database — it passed `protein_db="database/protein_db"` and
  raised `IndexError` rather than saying so when the directory was absent. The
  count is corrected above and the test now skips with a message.
- **Circular map: names containing `_` were drawn wrongly.** The organism name
  is italicised with mathtext, and the name was interpolated into
  `$\mathit{...}$` without escaping, so mathtext read its markup characters as
  markup. When `--organism` was not given the accession took its place, and
  `NC_053537.1` was drawn as "NC" with a subscript zero followed by "53537.1" —
  in the title and the centre label, in all three output formats. All of
  `$ { } ^ _ # & % ~` and the backslash are now escaped.
- **`scripts/get_database.sh` downloaded the previous database.** It kept its own
  copy of the Zenodo URL and MD5, which was not updated when the 3.0.0 database
  was published. The superseded record still exists and its checksum still
  matched, so the script fetched the older bundle — the one without the eight
  added genes — and exited 0. It now reads both constants from
  `plastanno/fetch_db.py`, the single place they are written.

### Changed

- **Gene names follow the majority usage in GenBank plastomes: psbN, ycf3, ycf4,
  clpP.** The synonym table mapped psbN to pbf1, a newer name that 88-97% of
  GenBank plastome records do not use (23% of those submitted in 2024 do). It now
  maps pbf1 to psbN, and pafI and pafII -- which the 3.0.0 database carries as
  profiles of their own beside ycf3 and ycf4 -- to ycf3 and ycf4; clpP1 to clpP is
  unchanged. The rename happens where it always did, after reconciliation, so no
  coordinate moves: on 30 development genomes every feature was identical once
  the old names were mapped. A renamed call that overlaps an existing call of the
  same gene is dropped rather than written twice. Renaming before reconciliation
  was tried and rejected: it changed which call won, not only its name.
- **Documentation brought up to 3.0.0.** `README.md` still described the
  pre-3.0.0 architecture and listed tRNAscan-SE as optional, which it is not
  under the default `--trna-mode hybrid`; `numpy`, `scipy` and `platformdirs`
  were missing from the dependency list. `docs/ARCHITECTURE.md` still gave the
  fixed-weight scoring formula that 3.0.0 does not use and reported 81 HMM
  profiles where the shipped database has 168.
- **Performance claims withdrawn from the public README.** The held-out F1 and
  the head-to-head against one other tool have been removed rather than
  updated: the reference databases were built before the evaluation split, so
  that set was largely represented in them, and the comparison used a scorer
  that has since been replaced. Measured performance will be published with the
  manuscript after an independent review of the scorer and protocol.
- **Schematic figures redrawn** from the code. `Fig2_reconciliation` is replaced
  by `Fig2_selection`, since the cross-engine reconciliation it depicted is
  neither the default nor a claim still made. `Fig3`, `Fig4` and `Fig7` are
  removed for the reasons above — `Fig7` asserted a leakage-free evaluation set
  that was not leakage-free.
- CI installs the dependencies 3.0.0 actually needs, and runs the test suite.

### Removed

- **Dead code, found by a static and a traced audit** (`parked/dead_code/FINDINGS.md`
  in the development repository): eight definitions referenced nowhere and never
  executed (`coords.locus_span`, `coords._touching`, `feature.Exon`,
  `reconcile.jaccard_overlap`, `TRNAIdentity.same_family`,
  `engine_b._normalize_trna_name`, `ambiguity.describe`, `writers._spliced_len`);
  the empty `plastanno/ml` and `plastanno/utils` packages; and
  `scripts/viz/plastome_circular_map.py`, a copy of the package's map module that
  had fallen behind it (it lacked the title-escaping fix). The writer used to load
  that copy on any error importing the package module, which would have replaced
  a broken module with old code silently; it now loads the package module only,
  and a failure skips the map with a message. No output changes.

## [3.0.0] — 2026-09-26

The pooled-architecture line reaches the public release — 149 commits in the
development repository between the 2.0.5 and 3.0.0 tags. The previous release
predates that line entirely, so this is the architecture the tool was refactored
into rather than a patch on top of it.

**A major version because upgrading changes results and requires more of the
environment.** Every changed default keeps a `legacy` setting that reproduces the
2.0.5 behaviour, so a run can be pinned to the old output if needed.

### Changed — defaults that alter annotation output

- `--mode pooled` — candidate pooling with a B-primary/A-rescue rule, replacing
  the cross-engine integration layer. `--mode legacy` restores it.
- `--trna-mode hybrid` — intron-free tRNA boundaries come from tRNAscan-SE while
  the set of loci, intron models and naming stay as before. Costs roughly 4x
  runtime. `--trna-mode legacy` restores ARAGORN/exon-DB boundaries and removes
  the tRNAscan-SE requirement.
- `--exon-mode aragorn` — ARAGORN's own structural intron call is preferred over
  the exon-database call at intron-bearing tRNA loci. `--exon-mode legacy`
  restores the previous ranking.
- `--intron-mode glocal` — **new.** For the seven intron-bearing tRNA (trnA-UGC,
  trnI-GAU, trnL-UAA, trnK-UUU, trnV-UAC, trnG-UCC, trnG-GCC), each reference
  exon is aligned end to end inside the existing call's window and donors vote
  per coordinate, so the boundary follows reference geometry instead of where
  local similarity tails off. It does not model the intron; the intron is the gap
  between the two exons. Inventory, naming and every other feature class are
  untouched. `--intron-mode legacy` restores ARAGORN's structural call.

### Changed — requirements

- **tRNAscan-SE is now required**, not optional. The default tRNA mode needs it
  and `pipeline.run` checks for the binary before any work starts, raising
  `TrnascanUnavailable` rather than failing later. Use `--trna-mode legacy` to
  run without it.
- **numpy and scipy are now required.** Reconciliation pairs the two engines'
  calls with a maximum-weight assignment (`scipy.optimize.linear_sum_assignment`)
  over a numpy cost matrix, on essentially every genome.
- `environment.yml` had described tRNAscan-SE as optional and omitted numpy and
  scipy; it, `pyproject.toml` and the conda recipe now agree.

### Fixed

- **`tRNA-???` aborted the whole genome.** ARAGORN writes that when it finds a
  tRNA structure it cannot assign an amino acid to — ordinary output, not
  corruption. The fail-loud parser treated it as an unreadable coordinate and
  raised, losing the entire annotation; three of sixty genomes in one benchmark
  sample died this way. One unassignable line now costs one candidate, with a
  warning. Genuinely malformed coordinates still raise.
- **`plastanno run --help` crashed.** A help string contained `84.1% legacy`,
  which argparse read as a format specifier (`% l` + `e`), so both `run --help`
  and `batch --help` raised instead of printing.
- **`fetch-db` could install where the tool would not look.** `fetch_db` and
  `paths` each resolved the user-data directory separately and the two copies had
  drifted: without `platformdirs`, `fetch-db` wrote to `~/.local/share/plastanno`
  while `db_root` skipped that location and returned the repo layout — so a user
  could download 266 MB and still be told the database was missing.
  `paths.user_data_parent` is now the single source of truth for both.

### Changed — reference database

The bundle gains eight genes the previous one lacked: chlB, chlL, chlN, lhbA,
pafI, pafII, rpl21 and ycf66, each with an HMM profile and a protein FASTA, with
`hmm_db/all_profiles.hmm` regenerated. Everything else is byte-identical to the
previous bundle. Published as Zenodo record 22960386 (concept DOI
10.5281/zenodo.20807994 continues to resolve to the newest version).

**Existing installations must re-fetch:** `plastanno fetch-db --force`.

`database_CHECKSUMS.sha256` is regenerated with 5634 entries. It now also covers
`boundary_db/*` and `exon_templates.json`, which ship in the repository but were
missing from the previous list — so `sha256sum -c` used to fail for every user.
The six `*.bak` entries, development snapshots that are not part of the package,
are dropped.

### Added — tests

Fourteen test files, 365 checks. All but one need no external data;
`test_relatives_ordering.py` drives Engine A against `database/protein_db`
and skips with a message when the database has not been downloaded:

    for t in tests/test_*.py; do python3 "$t" || echo "FAILED: $t"; done

The benchmark scoring machinery and its own tests are not in this repository;
they score against reference files that are not distributed. See
`tests/README.md`.

## [2.0.5] — 2026-09-11

Reported by a user: ycf1 was missing entirely from the output, and rps12 was
annotated as a 69 kb coding sequence. Both turned out to be symptoms of wider
defects.

### Fixed — annotation

- **ycf1 was deleted from 23 of the 111 DEV genomes that carry it.** The minimum
  length filter in `reconcile._select` drops any CDS below 0.6x its expected
  length; ycf1 is the most divergent plastid ORF, so Exonerate usually reports only
  a short conserved core (807 bp of a 5040 bp gene) and the IR-junction copy is
  genuinely truncated. ycf1 is now exempt from that filter, the length decision
  moves to `handle_ycf1` after ORF completion, and the completion window scales
  with the gene's own coding length. When only one copy is found the other is
  derived from the measured inverted-repeat symmetry (median error 3 bp) and marked
  as derived. *ycf1 F1 70.9 -> 79.8; ycf1 pseudogene sensitivity 0 -> 35/35.*
- **Frame-broken CDS.** Exonerate models frameshifts and reports them in its exon
  attributes, which the parser discarded; the resulting spans are not whole codons
  and both existing repair steps refuse to touch them. The indel count is now kept,
  and such a boundary is re-derived by scanning all three frames for a complete ORF.
  *46 -> 20 broken CDS (0.45% -> 0.19%); 19 of 26 rescues match the reference exactly.*
- **Missing 5' exon.** Short-exon recovery covered only petB/petD/rpl16 and searched
  first-exon lengths of 3-12 bp, so it could not recover an exon that is merely
  absent: rpoC1 (435 bp), atpF (145 bp), rps16 (40 bp) were annotated as exon 2
  alone. Recovery now fires whenever the catalog says the gene is multi-exon but one
  exon was produced, sizing its search from the reference alignment. *29 of 40 cases
  fixed.*

*DEV: F1 92.41 -> 92.73, CDS F1 93.02 -> 93.51, CDS TP 9574 -> 9631, FP 633 -> 590.
30 genomes improved, 0 regressed (sign test p < 1e-5). tRNA and rRNA unchanged.*

### Added — output

- **`.tbl` (NCBI 5-column feature table).** NCBI does not accept a GenBank flatfile
  as a submission; table2asn needs a feature table. Without one the annotation could
  not be submitted at all. Validated with NCBI's table2asn over six rounds:
  20 tool-attributable errors -> 3, and the three that remain are annotation
  boundaries, not format.

### Fixed — output format

- **GFF3 reported every intron-containing gene as one uninterrupted CDS**, ignoring
  exons. rps12 came out as ~70 kb; 28 genes were affected (trnK-UUU 2599 -> 73 bp,
  trnI-GAU 1015 -> 104 bp, clpP 2048 -> 591 bp). CDS lines are now one per exon with
  the spec-required phase.
- **Duplicate GFF3 feature IDs** (106 genomes): both rps12 copies share their 5'
  exon and so shared an ID, which a parser merges into one six-exon gene.
- **Gene features were written as `join()`** for all 23 intron-containing genes. A
  gene is one interval spanning its introns; only the coding feature is spliced.
  Trans-spliced rps12 keeps its join, with `/trans_splicing`.
- Pseudogenes follow the NCBI convention (a gene with `/pseudo`, no CDS) and stay
  out of the .faa/.ffn files; a CDS whose length is not a whole number of codons is
  written as partial with no invented translation; an RNA-edited initiator carries
  `/transl_except`.

### Fixed — benchmark

- **tRNA scoring under-counted by 128 features per run.** A tRNA may be named after
  its anticodon (trnA-UGC) or the codon it reads (trnA-GCA); the two are reverse
  complements of the same gene, and reference records use both. Requiring identical
  triplets scored correct calls as a false negative plus a false positive.
  *Measured tRNA F1 90.70 -> 93.53 — a correction to the measurement, not an
  improvement to the tool.* Numbers scored before and after this change are not
  directly comparable.

### Known limitations

- 20 CDS (0.19%) still have no readable frame, against 0.01% for PGA and 0.04% in
  the NCBI references. PGA reaches its figure by not annotating genes it cannot
  resolve (5.4 genes per genome in its own logs); Plastanno keeps them, flagged.
- 71.7% of remaining boundary errors are at the 5' end, median 63 bp.
- ycf15 and ycf68 are in the gene catalog but have no protein database, so neither
  engine can find them (92 false negatives on DEV).
- `NC_084420.1` exceeds the 300 s self-BLASTN timeout in IR detection (67,715 HSPs);
  pre-existing.
