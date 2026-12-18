# malaviR 1.4.0

**A new MalAvi release.** The bundled data are release 2026-12-18, which replaces release
2026-09-15. It has 5,197 lineages, and its alignment is 478 columns wide (see the barcode
window below). Of the 5,550 lineage names of release 2026-09-15, 162 are merged into
another lineage, 204 are removed, 53 keep their name with an updated sequence, and 5,131
keep their name and sequence; 13 names are new. `lineage_history_map()` gives the current
name of each. It covers the updates of all releases, so for these names it reports 122 as
`sequence_updated`: the 53 of this release and 69 of earlier ones.

- `extract_table()` returns nine tables for this release. Lineage History and Genomic
  Resources are filled for the first time; Removed Records and the Table of Lineage Names
  are new.
- Lineage History has four columns more than in version 1.3.3: `OLD_LABEL`, `NEW_LABEL`,
  `OLD_GENBANK_ACC` and `SEQ`. Genomic Resources no longer has the column `SOURCE`. For a
  release that predates these tables the empty table has the same columns, 14 and 10.
- `extract_cytb_extended()` (new) returns the 45 cytochrome *b* reads of this release that
  are longer than the barcode and are not in GenBank. Each is named by the accession and
  the lineage of its row in Genomic Resources.
- The `taxonomy` dataset covers the 2,314 host names of this release.

**The barcode window.** The cytochrome *b* barcode frame is 479 columns (gene positions
235-713), and releases up to 2026-09-15 contain all of it. Release 2026-12-18 contains
frame columns 2-479 instead: a 478 bp barcode with positions numbered 1-478, without the
first frame column, which is the last base of the forward primer. A bundled release now
states which it holds, as `metadata$window_first` in the bundle (1: the whole frame; 2: the
478 bp barcode). A bundle without it, such as release 2026-09-15, is read as
the whole frame.

Removing the first base moves the reading frame. In the 478 bp barcode, positions 1 and 2
are the end of a codon whose first base is not in the barcode, and the first complete codon
starts at position 3; the codon position of position *p* is ((*p* + `window_first` - 2) mod
3) + 1. Everything that translates or uses codon positions now follows the window:
translation, the stop-codon count and the reading-frame diagnosis in `lineage_qc()`, codon
positions and the synonymous/nonsynonymous classification in `lineage_qc()` and
`build_malavi_site_profile()`, and the classification of singletons in `lineage_screen()`.
Positions in results are the columns of the bundled alignment: 1-479 for a release with the
whole frame, 1-478 for a release cut to the barcode.

- `malavi_window()` (new) reports the window of the bundled release and where its first
  complete codon starts.
- `lineage_qc()`, `build_malavi_site_profile()`, `lineage_screen()` and `frame_to_malavi()`
  gain `window_first`. By default it comes from the bundled release. A reference supplied
  with a different width from the bundled alignment is read by its width: 478 columns as
  the 478 bp barcode and 479 as the whole frame, each with a message; any other width with
  the frame starting at its first column, as before, now with a warning asking for
  `window_first`. A `window_first` that contradicts the alignment (the bundled alignment of
  another width, or a supplied reference wider than the window) is refused, and so is a
  `site_profile` whose codon positions belong to another window. A supplied reference no
  longer needs `version` to name a bundled release. The default `expected_length` of
  `lineage_qc()` is the width of the window (479 or 478) instead of a fixed 479.
- `frame_to_malavi()` returns sequences that line up with the bundled alignment. For the
  478 bp barcode a haem ASV needs no padding and a leuc ASV gets only its two `N`s on the
  right. `frame_start` and `frame_end` are still frame columns 1-479; at the 478 bp barcode
  a window from frame column 1 loses that base with a warning, and `reference_length` must
  be 479.
- Positions shown to a person are numbered 1-478 in the 478 bp barcode. Positions in
  results (`position` in a site profile and in the `mutations` of `lineage_qc()`, the
  placement message) are columns of the alignment, so they already are: 1-479 for a
  release with the whole frame, 1-478 for a release cut to the barcode. The frame columns
  of `frame_to_malavi()` (`frame_start`, `frame_end`) stay frame columns 1-479; at the
  478 bp barcode its off-length message now gives both, for example "frame columns 2-479,
  barcode positions 1-478". At the whole frame the message is unchanged. One internal
  function converts a frame column to the position shown, with the same results as the
  MalAvi site's own (a column before the barcode is "before position 1").
- `extract_table()` reads two further tables when the bundled release carries them,
  `"Removed Records"` (`removed_records`) and `"Table of Lineage Names"`
  (`lineage_names`). For a release without them it returns an empty table with the
  attribute `malavi_absent` and the table's columns (37 for Removed Records, 3 for the
  Table of Lineage Names), and `extract_table("all")` lists them only when present.
- The `malavi_issues()` check "Lineage history names that do not resolve" follows each
  name through later renames, merges and removals, so a name that a later merge or removal
  takes further resolves, while a name renamed to itself or a chain of names that loops
  does not. It also checks the history events `genus_updated` and `species_updated` (a new
  genus or species label under the same name).
- `data-raw/process_release.R` records the window from the width of the release FASTA
  (479 or 478; any other width is refused), refuses an alignment that does not translate
  in that window's reading frame (a 478-column FASTA cut at the wrong end of the frame),
  and sizes the BLAST index to the width. It reads `RemovedRecords_<date>.xlsx` and
  `LineageNames_<date>.xlsx` when the release carries them, every cell as text, and refuses
  a file whose columns differ from the table's (or that has no header row); a blank
  cell in either table is `NA`, as in every other table; a release dated 2026-09-16 or
  later without either file is refused. These two files and the `LineageHistory` and
  `GenomicResources` files are found by their exact name, `<Prefix>_<YYYY-MM-DD>.xlsx`, so
  a file whose name only starts with the prefix is not read; two such files are refused.
  Each file is required from its own first date: `RemovedRecords` and `LineageNames` from
  2026-09-16, `LineageHistory` and `GenomicResources` from 2026-09-25, the date the release
  format gained them. A ZIP whose date tag is not a `YYYY-MM-DD` date, or from which
  nothing unpacks, is refused.

**Other changes.**

- `lineage_qc()` says when the query is identical to more than one lineage over the same
  number of positions, as a short sequence often is: the flag
  `N_lineages_identical_over_compared_positions`, a line in the printed result, and the
  names in `identical_lineages`. `nearest_lineage` is still the first of them.
- `lineage_qc()` and `blast_malavi()` read the `U` of an RNA sequence as `T`, with a
  message. Before, `lineage_qc()` treated each `U` as unknown and could name another
  lineage, and `blast_malavi()` stopped with an error from DECIPHER.
- `lineage_qc()` and `blast_malavi()` give a clear error for `NA` and for a vector of
  sequences, and `lineage_qc()` for a reference too short for the chimera screen (fewer
  than 120 columns).
- `clean_alignment(keep = )` accepts lineage names (`"SGS1"`) as well as full sequence
  names (`"P_SGS1_Plasmodium_relictum"`), and warns about names that are not in the
  alignment. Both were ignored without notice before.
- `lineage_history_map()` no longer ends the trail of a removed lineage in `NA`.
- The help of `match_taxonomy()` says that the result is sorted and has one row per
  distinct name, so it has to be joined on `malavi_species`. The help of `blast_malavi()`
  says that 100% covers only the aligned stretch.

On release 2026-09-15, the one bundled with version 1.3.4, every function gave what version
1.3.4 gave when called on the bundled alignment or on a supplied reference of its width. The
outputs of the main functions were captured with both versions and compared with
`identical()`; `tests/testthat/test-window-identity.R` keeps the cheaper part of that
comparison, on a copy of that release's alignment. The exceptions were the changes listed
above, among them that a supplied 478-column reference is now read as the 478 bp barcode, and
that calls whose `window_first`, `site_profile` or `reference_length` contradict the window are
refused.

# malaviR 1.3.4

**A seventh table, "Genomic Resources".** `extract_table("Genomic Resources")` (key
`genomic_resources`) lists genomes, transcriptomes and other large sequence records tied to
a cyt b lineage: the kind of record, its accession and database, its length, the host it
came from, the study and DOI, and where the row came from. The first rows are avian
haemosporidian mitochondrial genomes whose cytochrome b barcode
is identical to a MalAvi lineage over the whole 479 bp window (seeded 2026-10-14); records
whose barcode differs are not in the table. A bundled release that predates the table
returns it empty, with its eleven columns, so code written against it runs on every release.

# malaviR 1.3.3

**A sixth table, "Lineage History".** `extract_table("Lineage History")` (key
`lineage_history`) returns what changed about a lineage name and when: `sequence_updated`
(the name kept, the stored sequence replaced by a more complete one), `renamed`,
`merged_into` and `removed`, each with the old and new name and sequence, the date, the
reason, the source and the release it first appeared in. It follows the rule of 2026-09-24
that a partial lineage completed by a full sequence keeps its old name, and that no name is
changed without a public record of the change. A bundled release that predates the table
returns it empty, with its ten columns, so code written against it runs on every release.

**`lineage_history_map(names)`** follows names from an older analysis forward through that
table to the name in force now, reporting `unchanged`, `renamed`, `merged`, `removed`,
`sequence_updated` or `unknown`, with the trail of events walked.

**`malavi_issues()` gains a check, "Lineage history names that do not resolve"**: a history
row whose promise the release does not keep (a renamed or merged name still present, a
removed name still present, a target absent).

`data-raw/process_release.R` reads the `LineageHistory_<release>.xlsx` table when the ZIP
carries one and bundles it empty otherwise.

# malaviR 1.3.2

The sentence printed by the genus check is now shorter. It gives the count, the rule stated once, and the
lineage names. The per-lineage detail (neighbor counts, nearest sequence, distance) is
in the table the check computes, not in the sentence the website shows.

# malaviR 1.3.1

**`malavi_issues()` gains a check, "Parasite genus contradicts the nearest sequences".**
For every lineage with at least 300 determined positions it looks at the other sequences
within five mismatches over at least 300 comparable positions (pairwise deletion); when
there are at least three and three quarters or more of them carry one other genus, the
lineage is reported with its nearest sequence. In release 2026-09-15 that is 32 lineages.
The one that prompted it, POEPAL01, is recorded as *Haemoproteus* but is SGS1 with a single
substitution (and *Plasmodium* sp. at GenBank).

The all-pairs distances take about half a minute, so `data-raw/process_release.R` now
computes the table once at release build and stores it in the bundle as
`genus_outliers`; `malavi_issues()` reads it, falls back to computing it for a bundle that
predates the check, and a test recomputes it from the bundled alignment to prove the
stored table matches. The 2026-09-15 bundle was rebuilt with the table (the alignment and
tables in it are unchanged).

# malaviR 1.3.0

**Bundled MalAvi release 2026-09-15**, the first built from the rebuild's record store
rather than exported at Lund. `malavi_version()` now returns `"2026-09-15"`; the
2026-03-23 bundle is no longer shipped (the archived ZIP stays in `data-raw/`).

Compared with 2026-03-23: 5,520 lineages (+152 net; 153 added, STRALU01 renamed
STAL3), 18,675 host records (+182), 533 references (+7), 260 morphospecies links (+4),
610 vector records (unchanged). The Grand Lineage Summary's derived columns are
recomputed from the records at build time, so 321 lineages carry corrected host counts
or region flags relative to the 2026-03-23 file, most of them United States records
that never set NORTH_AMERICA. Eight corrections to previously published values are
carried (a longitude sign at Mata Seca State Park, a misspelled vector method, four host
genus placeholders, an accession spelling); each is logged with its reason in the
rebuild's `data/corrections.csv`.

`taxonomy` was rebuilt against the same clootl snapshot; 2 host species are new.

No code changes.

# malaviR 1.2.0

**`lineage_qc()` no longer returns a plausibility score.** The `score` element, the
`exp(-penalty/10)` mapping and its weights, and the four calls that were score cutoffs
(`plausible_new_lineage`, `review`, `strong_warning`, `possible_error`) are all removed.

The reason is that the score did not measure what it claimed to. Holding out 60 curated
lineages already in MalAvi and re-screening them put 26% of them in `strong_warning` or
`possible_error`, and every lineage more than 20 bp from its nearest neighbor came back
`possible_error` -- including L_PIRIE01, a described *Leucocytozoon* species, at a score of
0. No penalty term was normalized by distance, so the composite was in effect a divergence
measure, and divergence is the one property a genuinely new lineage has. It could not
separate an artifact from a discovery while its call names implied it could.

Everything it was built from is kept, because each piece is a checkable fact. `summary` is
now one row carrying all of them -- `n_mutations` and its breakdown
(`n_nonsynonymous`, `n_second_position_changes`, `n_transversions`), how unusual the
query's bases are for their sites (`n_invariant_site_changes`, `n_bases_never_observed`,
`n_rare_site_bases`), `n_stop_codons`, `n_comparable` and `chimera_delta` -- so `rbind`
across a set of sequences gives a table to sort, filter and model. Judging them is left to
the user, because a within-sample ASV set, a batch of new deposits, and a re-check of the
database itself do not want the same thresholds. `counts` is unchanged for code written
against the old shape.

`call` keeps only the outcomes that rest on a single fact: `known_lineage` (an exact match
over enough of the query), `contains_stop_codon` (renamed from
`invalid_or_strong_warning`), `possible_chimera`, `invalid_sequence`, and
`no_exact_match` as the residual -- which is a statement about the reference, not a
verdict on the query.

# malaviR 1.1.2

Fixes from an independent code and biology review of 1.1.1. Two of them change
answers users act on, so results from 1.1.1 and 1.1.2 are not comparable.

**A match is only "exact" over enough shared sequence.** Distances are computed with
pairwise deletion, so a reference sharing no determined position with the query also
scores 0. That 0 was read as an exact match, and `lineage_qc()` reported the query as a
known lineage on the strength of it: a 180 bp partial query with three real substitutions
came back `known_lineage` against a reference sharing 6 positions with it, and a query of
nothing but `N`s matched the first row of the alignment. With 3,338 of the 5,365 bundled
sequences partial, and partial queries screened since 1.1.0, this was ordinary use.
A distance-0 agreement now needs to rest on at least 60% of the query's determined
positions, and references below that floor rank last whatever their distance. The floor is
relative to the query rather than the fixed 300 positions used before, which a 180 bp query
could never reach against any reference. Two new flags say what used to be called an exact
match — `matches_known_lineage_over_short_overlap` and `no_comparable_reference_overlap` —
and `summary` gains `n_comparable`, the overlap the distance was measured over.

**`blast_malavi()` ranks by the alignment, not by the index score.** `top_n` was applied to
the `SearchIndex` k-mer score before anything was aligned, and that score does not put an
exact match first: `blast_malavi(<full SGS1>, top_n = 1)` returned `P_PADOM07` at 99.776%
and never reported the 100% self-match. Every hit is now aligned before the cut. A new
`ReferenceGapLength` column makes the counts reconcile for a query carrying an insertion.

**Ten host species in `taxonomy` were matched to the wrong bird.** The family/order epithet
step builds its pool from MalAvi's `FAMILY_NAME`, so where MalAvi files a genus under an old
family a lone same-epithet member of the current family can win — *Tiaris obscura*, a
Peruvian grassquit, had been matched to *Akialoa obscura*, an extinct Hawaiian honeycreeper.
A genus-changing match is now checked against the families clootl files the MalAvi genus in.
Separately, clootl's synonym columns hold semicolon-joined lists wherever another authority
splits an eBird species, and whole-cell comparison could never see inside them; 153 MalAvi
host names sit in one. Those are now searched, and a name found only inside a joined cell
gets a `-lump` label, because the MalAvi host concept is then narrower than the eBird species
it maps to.

Smaller fixes: `extract_table("all")` skipped the whitespace tidy every single-table call
applies (3,143 cells), and the tidy left non-breaking spaces in place; `sister_taxa()`
dropped the third and later children of a polytomy; the invariant-site penalty in
`lineage_qc()` could never fire; `frame_to_malavi()` aborted on an `NA` element and did not
strip interior whitespace.

# malaviR 1.1.1

`match_taxonomy()` now warns when it is given species names without `family` and `order`.

The family/order-constrained epithet match — the step that recovers genus reassignments
such as *Grus leucogeranus* to *Leucogeranus leucogeranus* — constrains its candidate pool
by the host's family, falling back to its order. Without them it cannot run, and it
previously skipped in silence. Called with a bare vector of names, 173 of MalAvi's own
2,339 host binomials came back `none` that the same function resolves when called with no
arguments, and nothing explained the difference.

No matching behavior changed. Either pass `family =` and `order =` alongside `species`,
or call `match_taxonomy()` with no arguments to use MalAvi's host list, which carries them.
For MalAvi host names the resolved crosswalk is already shipped as `malaviR::taxonomy`.

# malaviR 1.1.0

Changes to `lineage_qc()`. All four were found on 2026-08-20 with sequences that were not
clean 479 bp barcodes.
Results from 1.0.0 and 1.1.0 are not comparable, which is why the version moved.

## A partial barcode is now screened instead of rejected

Any length other than 479 bp previously returned `invalid_sequence` with every metric
`NA` — and the reading-frame diagnosis written to explain that situation sat below the
length gate and was unreachable. Since 3,340 of MalAvi's 5,368 lineages cover only part
of the barcode window, and a primer-trimmed amplicon (478 or 476 bp) or a one-primer
read is what submitters commonly send, the function could not screen the majority of
real queries. A partial read of a lineage MalAvi *already held* came back invalid rather
than as an exact match.

A shorter query is now placed into the 479 bp frame and screened in full. Padded
positions score as unknown, so nothing is invented; the metrics simply cover fewer
positions. A query that cannot be placed convincingly is still `invalid_sequence`, and a
query *longer* than the frame is still refused, because placing it would discard real
bases. New flag: `placed_in_malavi_frame`.

## The nearest lineage is ranked by rate of mismatch, not by count

Ranking on the raw count let a reference overlapping the query in few positions win by
having less to disagree over. A real candidate was reported nearest to a reference with
23 mismatches over only 133 comparable positions (82.7% identity, and the least-covered
sequence in the bundled alignment), ahead of its true relative at 38 mismatches over 477
(92.0%) — naming a *Plasmodium* as the closest relative of a *Haemoproteus*.

An exact match still wins whatever it covers: never reporting a known lineage as new
outranks a tidier neighbor list.

## The chimera screen now tests for chimeras

`possible_chimera_or_mixed_template_pattern` fired on **23.2%** of ordinary lineages
(leave-one-out over the release). `parent_switches >= 2` was met by 98.4% of them, and
the approximate two-parent distance sat near zero, so the call collapsed to "the nearest
single lineage is 3 bp or more away" — a divergence measure, which is the one property a
genuinely new lineage has.

Replaced with a two-parent breakpoint scan: for every breakpoint, the best prefix parent
plus the best suffix parent, compared against the best single parent. Calibrated on 200
real lineages (leave-one-out) as negatives and 200 synthetic spliced chimeras as
positives — see `data-raw/chimera_v2_eval.R`. At the shipped threshold: **91.5% of true
chimeras detected at 2.0% false positives.**

New guards: the two parents must differ from each other (`chimera_min_parent_distance`,
default 5 bp), each segment must be at least `chimera_min_segment` (default 60 bp), and a
reference must cover most of the query. `chimera_delta_threshold` moves from 3 to 8.
`chimera_min_parent_switches` is still reported but no longer takes part in the call.

## The frame-shift message names the indel

A shifted reading frame has two causes and the test cannot separate them: a short
amplicon padded on the wrong end (a handling artifact — the sequence is fine), or an
indel (a sequencing error — the sequence needs re-reading). The message named only the
first, and confidently. It now gives both, and offers the one thing that discriminates:
stop codons surviving correct placement point to an indel.
