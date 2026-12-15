## Quality-control screen for a single candidate MalAvi cytochrome b lineage.
## See internal.R for the shared, dependency-light QC helpers and for
## the fixed scoring weights (.lineage_qc_weights / .lineage_qc_settings).

#' Build a per-site base profile of a MalAvi alignment
#'
#' \strong{Experimental.} A helper used by \code{\link{lineage_qc}}. In an
#' aligned set of sequences, every column (a
#' "site", i.e. one position along the barcode) lines up the same base
#' across all lineages. This function walks the alignment column by column and
#' records, for each site, which DNA bases (A/C/G/T) occur there and how often --
#' the consensus (most common) base, how variable the site is, and so on. The QC
#' functions use that summary to judge whether a query's base at a given site
#' looks typical of the lineages currently in MalAvi (e.g. a base never seen at
#' that site, or a change at a site that never varies, is suspicious).
#'
#' Building the profile from the bundled alignment is very fast (seconds). But, if you
#' are screening many sequences, consider building it once and passing it to \code{lineage_qc}
#' through its \code{site_profile} argument.
#'
#' @param reference A reference alignment: a \code{DNAbin} alignment (e.g. from
#'   \code{\link{extract_alignment}}) or a named character vector of equal-length
#'   aligned sequences. Leave it \code{NULL} (the default) to profile the bundled
#'   MalAvi alignment, which is the usual case; only supply \code{reference} if
#'   you want to profile your own alignment instead.
#' @param version Which bundled MalAvi release to profile. Only consulted when
#'   \code{reference = NULL} (it selects which bundled alignment to load, and is
#'   ignored if you pass your own \code{reference}). A date string such as
#'   \code{"2026-03-23"}, or \code{"latest"} (default) for the newest bundled
#'   release.
#' @param pseudocount Smoothing pseudocount added to each base count when
#'   computing per-site frequencies (default 0.01). Without it, a base that never
#'   occurs at a site would have frequency exactly 0, and the per-site log
#'   likelihood computed from these frequencies would hit \code{log(0) = -Inf}.
#'   Adding a
#'   small amount to every base lifts those zeros just off the floor. A small
#'   value (0.01) barely perturbs the observed frequencies, so genuinely
#'   unobserved bases stay very rare (and thus stay flag-worthy); a larger value
#'   would make never-seen bases look more ordinary.
#' @param window_first The first frame column in the alignment: 1 (a 479-column
#'   alignment) or 2 (a 478-column alignment that starts at frame column 2). It
#'   sets \code{codon_position}. Leave it \code{NULL} (the default) to take it
#'   from the bundled release; see \emph{Reading frame} in
#'   \code{\link{lineage_qc}} for how a supplied \code{reference} is read.
#' @return A \code{data.frame} with one row per alignment position (one row per
#'   column of the alignment):
#'   \describe{
#'     \item{\code{position}}{the site's index along the barcode, i.e. its 1-based
#'       column number in the alignment (1 = first aligned base). For a
#'       479-column release that is the frame position (1-479); for a release cut
#'       to the 478 bp barcode it is the barcode position (1-478).}
#'     \item{\code{codon_position}}{where the site falls within its codon: 1, 2,
#'       or 3. In a 479-column alignment reading frame 1 starts at position 1
#'       (position 1 -> 1, 2 -> 2, 3 -> 3, 4 -> 1, ...). In the 478-column
#'       alignment of a release that starts at frame column 2, position 1 is
#'       codon position 2 (position 1 -> 2, 2 -> 3, 3 -> 1, ...); see
#'       \code{\link{malavi_window}}. Third-position sites tolerate synonymous
#'       change, so this flags how constrained the site is expected to be.}
#'     \item{\code{n_seqs}}{number of sequences with a called base (A/C/G/T)
#'       at the site (i.e. not a gap or ambiguity).}
#'     \item{\code{count_A}, \code{count_C}, \code{count_G}, \code{count_T}}{number
#'       of sequences carrying each base at the site.}
#'     \item{\code{freq_A}, \code{freq_C}, \code{freq_G}, \code{freq_T}}{the
#'       smoothed \emph{proportion} of sequences carrying each base at the site,
#'       computed as \code{(count + pseudocount) / (n_seqs + 4 * pseudocount)};
#'       the four base frequencies at a site therefore sum to 1.}
#'     \item{\code{major_base}}{the most common base at the site (the consensus).}
#'     \item{\code{n_observed_alleles}}{how many of the four bases are seen at all.}
#'     \item{\code{observed_alleles}}{those bases as a string, e.g. \code{"AG"}.}
#'     \item{\code{invariant}}{\code{TRUE} if only one base is ever seen at the site.}
#'     \item{\code{entropy}}{Shannon entropy of the observed bases; 0 at an
#'       invariant site, higher at variable ones.}
#'   }
#' @seealso \code{\link{lineage_qc}}
#' @examples
#' profile <- build_malavi_site_profile()
#' head(profile)
#' @export
build_malavi_site_profile <- function(reference = NULL, version = "latest",
                                      pseudocount = 0.01, window_first = NULL) {
  charmat <- .qc_char_matrix(reference, version)
  ## the reading frame of this alignment: given, or from the bundled release
  window_first <- .malavi_window_for(
    window_first, n_columns = ncol(charmat), reference_supplied = !is.null(reference),
    version = version)
  .qc_site_profile(charmat, pseudocount = pseudocount, window_first = window_first)
}

#' Quality-control screen for a candidate MalAvi lineage
#'
#' \strong{Experimental, use with caution.} A lightweight plausibility screen for
#' a single, already-aligned cytochrome \emph{b} barcode (the width of the bundled
#' alignment by default: 479 bp, or 478 bp for a release cut to the 478 bp
#' barcode). It
#' does \strong{not} decide whether a lineage is real; it flags features that are
#' surprising relative to curated MalAvi diversity so you can review them by hand.
#' A warning means that the feature should be checked, not that it is an error.
#'
#' The query must already be aligned to the MalAvi barcode (same length and
#' reading frame as the reference). For an unaligned sequence, find its closest
#' lineages first with \code{\link{blast_malavi}}.
#'
#' \strong{The screen reports counts, not a verdict.} Up to version 1.1.2 it also
#' returned a composite \code{score} in \code{[0, 1]}, built by weighting these
#' counts into a penalty and mapping it through \code{exp(-penalty/10)} to calls
#' of \code{plausible_new_lineage} / \code{review} / \code{strong_warning} /
#' \code{possible_error}. That score is gone. Leave-one-out on 60 curated bundled
#' lineages put 26\% of them in \code{strong_warning} or \code{possible_error},
#' and every lineage more than 20 bp from its nearest neighbor came out
#' \code{possible_error} -- including a described \emph{Leucocytozoon} species at
#' a score of 0. No term was normalized by distance, so the composite was in
#' effect a measure of how divergent a sequence is, and divergence is the one
#' property a genuinely new lineage has. It could not distinguish a sequencing artifact from a
#' genuinely new lineage, although the names of its calls implied that it could.
#'
#' What remains is each of the counts the score was built from, in
#' \code{summary} as one row per query, so that \code{rbind}-ing the summaries of a
#' set of sequences gives a table to sort, filter and model. Each count is a fact that
#' can be checked. Judging the counts is left
#' to you, because the appropriate thresholds depend on what you are screening: a within-sample ASV set,
#' a set of new deposits, and a re-check of the database itself do not want the
#' same thresholds. The
#' translation uses genetic code 4 (protozoan mitochondrial), the correct code
#' for avian haemosporidians. The bundled MalAvi version, genetic code, and
#' expected length used for a given result are recorded on the returned object
#' (\code{attr(x, "malavi_meta")}) and shown when it is printed; so is
#' \code{window_first} when the reading frame is that of the 478 bp barcode
#' (printed as "barcode window: frame columns 2-479"). At window 1
#' \code{window_first} is not recorded and nothing about the window is printed.
#' A result whose \code{malavi_meta} attribute, or its \code{window_first}
#' element, is missing is read as window 1. Such a result can come from
#' operations that drop attributes, such as \code{dplyr} verbs or \code{rbind}
#' on the summaries.
#'
#' @section Reading frame:
#' Translation, codon positions and the synonymous/nonsynonymous classification
#' follow the barcode's reading frame, which starts at frame column 1 (see
#' \code{\link{malavi_window}}). In a 479-column alignment that is position 1. In
#' the 478-column alignment of a release that starts at frame column 2, positions
#' 1 and 2 are the end of a codon whose first base is not in the barcode, and the
#' first complete codon starts at position 3; those two positions are compared and
#' counted like any other, but their codon is not translated. The window is taken
#' from the bundled release. A \code{reference} you supply is read by its width
#' unless you set \code{window_first}: with the bundled alignment's width (for
#' example the bundled alignment with one lineage held out) it is read in the
#' bundled release's frame; otherwise a 478-column reference is read as the
#' 478 bp barcode and a 479-column one as the whole frame, each with a message
#' saying so; a reference of any other width is read with the frame starting at
#' its first column, with a warning asking you to set \code{window_first}.
#' A \code{window_first} you set must fit the alignment: the bundled alignment
#' must have exactly the window's width, and a supplied reference may not be
#' wider than it. A \code{site_profile} you supply must have the codon
#' positions of the window in use.
#'
#' @section Screening a lineage that is already in MalAvi:
#' The screen compares the query against every sequence in \code{reference}. A
#' query taken from the MalAvi release is therefore in its own reference: it
#' matches itself at distance 0 and always returns \code{call = "known_lineage"},
#' whatever its own quality. In that case the result is a pass that looks confident rather
#' than an error, so the problem is easy to miss.
#'
#' To QC a lineage that is already in the database, hold it out of the reference:
#'
#' \preformatted{
#' aln   <- extract_alignment()
#' i     <- which(clean_names(rownames(aln)) == "SGS1")
#' query <- paste(as.character(aln[i, ]), collapse = "")
#' qc    <- lineage_qc(query, reference = aln[-i, ])
#' }
#'
#' Note that a lineage with a synonym in the alignment (a partial sequence
#' compatible with it, see \code{\link{synonymy_report}}) will still match that
#' synonym at or near distance 0 after the leave-one-out. To screen every lineage
#' at once, use \code{\link{lineage_screen}} instead, which is built for that and
#' judges each lineage against the diversity of all the others.
#'
#' @section Flags:
#' \code{flags} is a character vector of short tags you can filter on. The ones
#' you may see:
#' \describe{
#'   \item{\code{wrong_length_*}}{the query is not the expected barcode length.}
#'   \item{\code{contains_gaps}, \code{contains_N}, \code{contains_ambiguity_codes},
#'     \code{invalid_or_disallowed_characters}}{the query is not clean A/C/G/T.}
#'   \item{\code{contains_stop_codon}}{translation (the barcode's reading frame,
#'     genetic code 4) contains a stop codon -- a strong sign of an error or wrong
#'     frame.}
#'   \item{\code{placed_in_malavi_frame}}{the query was shorter than the reference
#'     alignment and was placed into it before screening, with the uncovered
#'     positions scored as unknown rather than as differences. A partial barcode is
#'     ordinary -- most MalAvi lineages cover only part of the window -- so this
#'     records what was done, not a fault. The message gives the position it was
#'     placed at, a column of the reference alignment: a frame position 1-479 for
#'     a 479-column reference, a barcode position 1-478 for the 478 bp barcode. A query that cannot be placed convincingly, or one LONGER than the
#'     window, is still \code{invalid_sequence}.}
#'   \item{\code{possible_frame_shift_check_padding}}{the query has stop codons in
#'     the barcode's reading frame (frame 1) but none in one of the frames one or
#'     two bases from it (frames 2 and 3), so the reading frame is shifted. Two
#'     causes produce this and the flag cannot separate them: a short amplicon
#'     padded on the wrong end (a handling artifact -- the sequence is fine and
#'     only needs re-placing), or an indel (a sequencing error -- the sequence
#'     needs re-reading). The other warnings on such a query (divergence,
#'     chimera, nonsynonymous counts) are artifacts of the shift either way;
#'     re-place the sequence in the barcode (see
#'     \code{\link{frame_to_malavi}}) and screen it again. Stop codons that
#'     survive correct placement point to an indel.}
#'   \item{\code{exact_match_to_known_lineage}, \code{near_known_lineage},
#'     \code{moderately_divergent_from_known_lineages},
#'     \code{highly_divergent_from_known_lineages}}{how far the query sits from the
#'     nearest known lineage.}
#'   \item{\code{N_lineages_identical_over_compared_positions}}{the query is an
#'     exact match, but to N lineages rather than one: all of them agree with it
#'     over the same number of positions (\code{n_comparable}), so the query cannot
#'     tell them apart. \code{nearest_lineage} is only the first of them in the
#'     alignment; \code{identical_lineages} in the result names them all. A partial
#'     barcode often does this.}
#'   \item{\code{matches_known_lineage_over_short_overlap}}{the query agrees with
#'     a known lineage at every position the two can be compared at, but those
#'     positions cover too little of the query (less than 60\% of its determined
#'     bases) to call it that lineage. The query is \emph{compatible} with the
#'     lineage, not identified as it; \code{n_comparable} in \code{summary} gives
#'     the overlap. Sequence the rest of the barcode before deciding. Distances are
#'     computed with pairwise deletion, so this is what a partial query looks like
#'     against a reference determined in a different part of the window.}
#'   \item{\code{no_comparable_reference_overlap}}{no reference shares a single
#'     determined position with the query, so \code{nearest_distance} is \code{NA}
#'     and no distance-based flag is given. A query that is all \code{N}s does this.}
#'   \item{\code{N_changes_at_invariant_sites}}{changes at sites that never vary
#'     in MalAvi (very suspicious).}
#'   \item{\code{N_bases_never_observed_at_their_sites}}{bases never seen at that
#'     site in MalAvi.}
#'   \item{\code{N_rare_bases_at_sites}}{bases that are real but rare at that site.}
#'   \item{\code{N_nonsynonymous_changes_vs_nearest_lineage},
#'     \code{N_second_codon_position_changes_vs_nearest_lineage},
#'     \code{N_transversions_vs_nearest_lineage}}{unusual mutation types relative
#'     to the nearest lineage.}
#'   \item{\code{possible_chimera_or_mixed_template_pattern}}{two reference
#'     lineages, spliced at one breakpoint, explain the query materially better than
#'     any single lineage does -- and those two parents are themselves
#'     distinguishable. A heuristic flag for manual review, not a formal
#'     recombination test. Calibrated against 200 real lineages and 200 synthetic
#'     chimeras: about 91% of true chimeras caught at about 2% false positives. Before
#'     version 1.1.0 this fired on 23% of ordinary lineages and was in effect a
#'     divergence measure; see NEWS.md.}
#' }
#'
#' @param query A single candidate barcode as a character string. Whitespace is
#'   stripped and the sequence is upper-cased. A \code{U} (RNA) is read as
#'   \code{T}, with a message, and the query is flagged
#'   \code{invalid_or_disallowed_characters}.
#' @param reference Reference alignment of curated lineages: a \code{DNAbin}
#'   alignment, a named character vector, or \code{NULL} (default) to use the
#'   bundled MalAvi alignment for \code{version}.
#' @param site_profile Optional precomputed profile from
#'   \code{\link{build_malavi_site_profile}}; built from \code{reference} when
#'   \code{NULL}. Supply it to avoid rebuilding when screening many sequences.
#' @param version MalAvi release to use when \code{reference} is \code{NULL}; a
#'   date string or \code{"latest"} (default).
#' @param expected_length Expected barcode length in bp. \code{NULL} (the
#'   default) means the width of the window in use: 479 for a release with the
#'   whole frame, 478 for a release cut to the 478 bp barcode (see
#'   \code{\link{malavi_window}}). A query of a different length is flagged
#'   \code{wrong_length_*}; one that is shorter than the reference is placed into
#'   it, and one that still does not fit is reported as \code{invalid_sequence}.
#' @param rare_base_frequency Smoothed frequency below which a base counts as
#'   "rare" at its site (default 0.01).
#' @param allow_ambiguity If \code{FALSE} (default), gaps and IUPAC ambiguity
#'   codes in the query are flagged.
#' @param chimera_check Whether to run the sliding-window chimera screen
#'   (default \code{TRUE}). It needs a reference of at least 120 columns.
#' @param pseudocount Smoothing pseudocount passed to
#'   \code{\link{build_malavi_site_profile}} when \code{site_profile} is
#'   \code{NULL}.
#' @param details If \code{TRUE}, the result also carries the full amino-acid
#'   translation, the per-site profile score, and the chimera result. Default
#'   \code{FALSE} keeps the object small.
#' @param genetic_code Genetic code for translation. Only NCBI code \code{4}
#'   (protozoan mitochondrial) is implemented; it is the correct code for avian
#'   haemosporidians.
#' @param window_first The first frame column in the reference alignment: 1 (a
#'   479-column alignment) or 2 (a 478-column alignment that starts at frame
#'   column 2). \code{NULL} (the default) takes it as described under
#'   \emph{Reading frame}.
#' @return An object of class \code{malavi_lineage_qc}: a list with
#'   \describe{
#'     \item{\code{call}}{the overall verdict: \code{known_lineage} (an exact match
#'       covering enough of the query -- see \code{matches_known_lineage_over_short_overlap}
#'       under \emph{Flags} for what happens when it does not),
#'       \code{contains_stop_codon} (translation in the barcode's reading frame
#'       hits a stop, so the sequence or its frame is wrong), \code{possible_chimera},
#'       \code{no_exact_match} (the residual: nothing in the reference is
#'       identical to it, which is a statement about the reference rather than a
#'       verdict on the query), or \code{invalid_sequence} (could not be
#'       screened at all).}
#'     \item{\code{summary}}{one row of numbers for this query: \code{call}, the
#'       \code{nearest_lineage} and \code{nearest_distance} (Hamming distance to
#'       it), \code{n_comparable} (how many positions that distance was measured
#'       over -- a distance of 0 across 6 shared positions is a much weaker
#'       statement than the same distance across 478), \code{n_mutations} versus
#'       that lineage and the breakdown of them
#'       (\code{n_nonsynonymous}, \code{n_second_position_changes},
#'       \code{n_transversions}), how unusual the query's bases are for their sites
#'       (\code{n_invariant_site_changes}, \code{n_bases_never_observed},
#'       \code{n_rare_site_bases}), \code{n_stop_codons}, and
#'       \code{chimera_delta}. \code{rbind} these across many queries to get an
#'       analysis-ready table.}
#'     \item{\code{flags}}{the character vector of warnings (see \emph{Flags}).}
#'     \item{\code{counts}}{a named integer vector of the per-category site and
#'       mutation counts. Kept for code written against the pre-1.2.0 shape; the
#'       same numbers are in \code{summary}.}
#'     \item{\code{nearest}}{a data frame of the five nearest known lineages and
#'       their distances.}
#'     \item{\code{mutations}}{one row per difference from the nearest lineage,
#'       annotated with codon position, amino-acid change, transition/transversion,
#'       and whether the query base is seen at that site in MalAvi. Its
#'       \code{position} is the column of the reference alignment, so in the
#'       478 bp barcode it is the barcode position (1-478).}
#'   }
#'   When the query is identical to more than one lineage over the same number of
#'   positions, the list also holds \code{identical_lineages}, a character vector of
#'   their sequence names.
#'   With \code{details = TRUE} the list also holds \code{translation},
#'   \code{site_profile_score}, and \code{chimera}. A \code{message} element is
#'   present only when the query could not be screened (\code{invalid_sequence})
#'   or when the reading-frame diagnosis fired
#'   (\code{possible_frame_shift_check_padding}); it explains what to do next.
#' @seealso \code{\link{lineage_screen}},
#'   \code{\link{build_malavi_site_profile}}, \code{\link{blast_malavi}}
#' @examples
#' ## screen a known lineage against the bundled alignment (expect a clean pass)
#' aln <- extract_alignment()
#' seq <- paste(as.character(aln[1, ]), collapse = "")
#' qc <- lineage_qc(seq)
#' qc
#' qc$summary
#' @export
lineage_qc <- function(query, reference = NULL, site_profile = NULL,
                       version = "latest",
                       expected_length = NULL, rare_base_frequency = 0.01,
                       allow_ambiguity = FALSE, chimera_check = TRUE,
                       pseudocount = 0.01, details = FALSE, genetic_code = 4,
                       window_first = NULL) {
  if (genetic_code != 4) {
    stop("lineage_qc() currently implements only genetic_code = 4 ",
         "(protozoan mitochondrial code), which is correct for haemosporidians.",
         call. = FALSE)
  }
  .qc_check_one_sequence(query, "query")

  ## build (or reuse) the coded reference and its site profile once
  charmat   <- .qc_char_matrix(reference, version)
  refcode   <- .qc_code_matrix(charmat)
  ref_names <- rownames(charmat)

  ## The reading frame of the reference (R/window.R): given (and checked against
  ## the reference), or the bundled release's, or read from the width of a
  ## supplied reference (with a message or warning saying which frame was assumed
  ## when that width is not the bundled alignment's).
  window_first <- .malavi_window_for(
    window_first, n_columns = ncol(charmat), reference_supplied = !is.null(reference),
    version = version)
  ## The expected query length is the width of that window unless given: 479 for
  ## every release up to 2026-09-15 (as the old fixed default was), 478 for a
  ## release cut to the 478 bp barcode.
  ## (stored as a double, the type the old default 479 had, so the value stamped
  ## on the result is unchanged)
  if (is.null(expected_length)) {
    expected_length <- as.numeric(.malavi_window_width(window_first))
  }

  settings <- .lineage_qc_settings(expected_length, rare_base_frequency,
                                   window_first = window_first)

  if (is.null(site_profile)) {
    site_profile <- .qc_site_profile(charmat, pseudocount = pseudocount,
                                     window_first = window_first)
  } else {
    ## A site profile supplied by the caller carries its own codon positions,
    ## fixed when it was built. If they are not the codon positions of the window
    ## this call resolved, the mutations table would report one reading frame and
    ## the translation another, so the call is refused (R/window.R).
    .qc_check_profile_frame(site_profile, window_first)
  }
  code <- .qc_genetic_code_4()

  out <- .lineage_qc_core(query, charmat, refcode, ref_names, site_profile, code,
                          allow_ambiguity, chimera_check, settings, details)

  ## stamp provenance so a saved result records what it was screened against.
  ## The MalAvi version is only meaningful when the bundled alignment was used;
  ## a user-supplied reference gets NA.
  mv <- if (is.null(reference)) .malavi_resolve_version(version) else NA_character_
  ## The reading frame is stamped as `window_first` when it is not 1, so a saved
  ## result screened on the 478 bp barcode records that frame. At window_first =
  ## 1 the element is left out (absent means 1, as in a bundle's metadata), so
  ## every result at window 1 stays identical() to version 1.3.4.
  ## (.malavi_attach_meta() drops NULL entries.)
  .malavi_attach_meta(out, malavi_version = mv,
                      genetic_code = genetic_code,
                      expected_length = expected_length,
                      window_first = if (window_first != 1L) window_first else NULL)
}

## Core lineage QC, working from a pre-built coded reference and site profile so
## downstream callers can run it per variant without re-coding the reference.
## `settings` is the merged list from .lineage_qc_settings(). All arguments are
## already validated/prepared by the callers.
.lineage_qc_core <- function(query, charmat, refcode, ref_names, site_profile,
                             code, allow_ambiguity, chimera_check, settings,
                             details) {
  query  <- .qc_clean_seq(query)
  qchars <- strsplit(query, "", fixed = TRUE)[[1]]
  expected_length <- settings$expected_length
  ## the reading frame of the reference (R/window.R); 1 unless the caller set it
  window_first <- if (is.null(settings$window_first)) 1L else settings$window_first

  flags <- character(0)
  query_length <- nchar(query)
  placement_message <- NULL

  ## ---- basic sequence validation ----
  if (query_length != expected_length) {
    flags <- c(flags, paste0("wrong_length_expected_", expected_length,
                             "_observed_", query_length))
  }
  valid_chars <- if (allow_ambiguity) "^[ACGTRYSWKMBDHVN-]+$" else "^[ACGT]+$"
  if (!grepl(valid_chars, query)) flags <- c(flags, "invalid_or_disallowed_characters")
  if (grepl("-", query, fixed = TRUE)) flags <- c(flags, "contains_gaps")
  if (grepl("N", query, fixed = TRUE)) flags <- c(flags, "contains_N")
  if (grepl("[RYSWKMBDHV]", query))    flags <- c(flags, "contains_ambiguity_codes")
  ## an RNA sequence: flagged above, then read as DNA. Left as U, every T site would
  ## count as unknown and the nearest lineage would rest on the other sites alone.
  query  <- .qc_read_u_as_t(query)
  qchars <- strsplit(query, "", fixed = TRUE)[[1]]

  ## A query SHORTER than the frame is placed into it and screened in full.
  ##
  ## A partial barcode is the ordinary case, not an error: 3,340 of MalAvi's 5,368
  ## lineages cover only part of the 479 bp window, and a primer-trimmed amplicon (478 or
  ## 476 bp) or a one-primer read is exactly what a submitter sends. Until 2026-08-20 any
  ## length but 479 returned `invalid_sequence` and skipped every sequence metric -- and
  ## the reading-frame diagnosis written to explain that very situation sat below the gate,
  ## unreachable. A curator screening a 478 bp candidate was told only "not 479", with no
  ## distance to anything.
  ##
  ## The padded positions are scored as unknown, exactly as gaps in a reference are, so
  ## nothing is invented: the metrics simply cover fewer positions, and `n_comparable`
  ## records how many. Registration refuses rather than guessing when the query does not
  ## land convincingly, and a query LONGER than the frame is still returned invalid --
  ## placing it would mean discarding real bases, which is a curator's decision.
  if (query_length < nrow(site_profile)) {
    placement <- .qc_register(.qc_code_vec(qchars), refcode)
    if (!is.null(placement)) {
      lead <- placement$offset
      trail <- nrow(site_profile) - query_length - lead
      qchars <- c(rep("-", lead), qchars, rep("-", trail))
      query  <- paste(qchars, collapse = "")
      flags  <- c(flags, "placed_in_malavi_frame")
      ## "frame position" for a 479-column reference, as before; "position" for
      ## the 478 bp barcode, whose positions are numbered 1-478. lead + 1 is a
      ## column of the reference alignment, not a frame column, so it is already
      ## the number to show (barcode position lead + 1 at window 2) and does not
      ## go through .malavi_position_label() (R/window.R).
      placement_message <- paste0(
        "The query is ", query_length, " bp and was placed at ",
        .malavi_position_word(window_first), " ",
        lead + 1L, " of the ", nrow(site_profile), " bp MalAvi window (",
        lead, " position(s) before it, ", trail, " after) before screening. ",
        "Those positions are scored as unknown, not as differences. A partial ",
        "barcode is ordinary -- most MalAvi lineages are one.")
      query_length <- nchar(query)
    }
  }

  ## If the length still does not match the reference, the per-site and per-codon
  ## metrics cannot be computed. Return a useful invalid-sequence result.
  if (query_length != nrow(site_profile)) {
    out <- list(
      summary = data.frame(call = "invalid_sequence",
                           nearest_lineage = NA_character_, nearest_distance = NA_real_,
                           n_comparable = NA_integer_,
                           n_mutations = NA_integer_, n_nonsynonymous = NA_integer_,
                           n_second_position_changes = NA_integer_,
                           n_transversions = NA_integer_,
                           n_invariant_site_changes = NA_integer_,
                           n_bases_never_observed = NA_integer_,
                           n_rare_site_bases = NA_integer_,
                           n_stop_codons = NA_integer_,
                           chimera_delta = NA_real_, stringsAsFactors = FALSE),
      call = "invalid_sequence", flags = unique(flags),
      query_length = query_length,
      message = paste("Query length does not match the expected MalAvi barcode",
                      "length; downstream QC was skipped. Align the query to the",
                      "reference first (see blast_malavi).")
    )
    class(out) <- c("malavi_lineage_qc", class(out))
    return(out)
  }

  ## ---- translation / stop codons ----
  aa <- .qc_translate(qchars, code, window_first = window_first)
  n_stop_codons <- sum(aa == "*")
  has_stop_codon <- n_stop_codons > 0
  has_unknown_aa <- any(aa == "X")
  if (has_stop_codon) flags <- c(flags, "contains_stop_codon")
  if (has_unknown_aa) flags <- c(flags, "contains_unknown_amino_acid_after_translation")

  ## ---- reading-frame diagnosis ----
  ## A query that is the right length but stop-ridden in frame 1 is often not
  ## biologically odd at all: it is a shorter amplicon padded on the wrong end,
  ## so the barcode sits in frame 2 or 3. (A primer-trimmed Haemoproteus/
  ## Plasmodium ASV is 478 bp covering frame positions 2-479, so padding it with
  ## N at the 3' end instead of the 5' end produces exactly this.) Only checked
  ## when frame 1 already has a stop, so this can add a flag to a sequence being
  ## rejected but can never rescue one that passes.
  frame_message <- NULL
  if (has_stop_codon) {
    frame_stops <- .qc_frame_stop_counts(qchars, code, window_first = window_first)
    clean_frames <- which(frame_stops == 0L)
    if (length(clean_frames) > 0) {
      flags <- c(flags, "possible_frame_shift_check_padding")
      frame_message <- paste0(
        "The query translates with ", n_stop_codons,
        " stop codon(s) in frame 1, but is stop-free in frame ",
        paste(clean_frames, collapse = " and "),
        ". Two things produce this and the test cannot tell them apart. ",
        "Either a short amplicon was padded on the wrong end -- a handling ",
        "artifact, and the sequence itself is fine -- or there is an indel ",
        "shifting the reading frame, which is a sequencing error and needs ",
        "the sequence re-read rather than re-placed. Check that the sequence ",
        "is placed in the MalAvi ", .malavi_window_phrase(window_first),
        " first (see frame_to_malavi); if ",
        "the stops persist once it is correctly placed, suspect an indel."
      )
    }
  }

  ## ---- nearest known lineage ----
  qcode   <- .qc_code_vec(qchars)
  ranked  <- .qc_nearest(qcode, refcode, ref_names, top_n = nrow(refcode))
  nearest <- utils::head(ranked, 5L)
  min_distance   <- nearest$distance[1]
  min_comparable <- nearest$n_comparable[1]

  ## How far the query sits from the nearest known lineage -- but only once we know
  ## the comparison rests on enough shared positions to mean anything.
  ##
  ## Distance is computed with pairwise deletion, so a reference sharing no determined
  ## position with the query also scores 0. Before 1.1.2 that 0 was read as an exact
  ## match, and the query came back `known_lineage` on the strength of an overlap of 6
  ## positions -- or of none at all. `.qc_min_comparable()` is the same floor
  ## `.qc_nearest()` ranks by, so the flag agrees with the ordering that produced it.
  enough_comparable <- .qc_min_comparable(sum(qcode > 0L))
  identical_lineages <- character(0)
  if (min_comparable == 0L) {
    ## Nothing was compared. The distance is not a number the user should act on,
    ## and neither is the lineage name attached to it: every reference tied at 0
    ## comparable positions and the winner is simply the first row of the alignment.
    flags <- c(flags, "no_comparable_reference_overlap")
    min_distance <- NA_integer_
  } else if (min_distance == 0 && min_comparable < enough_comparable) {
    ## agrees everywhere the two sequences can be compared, but over too little of the
    ## query to call it that lineage: compatible, not identified
    flags <- c(flags, "matches_known_lineage_over_short_overlap")
  } else if (min_distance == 0) {
    flags <- c(flags, "exact_match_to_known_lineage")
    ## A short query can be identical to several lineages over as many positions as
    ## it is to the one reported. The order among them is only their order in the
    ## alignment, so say how many there are. (One lineage can have two sequence
    ## names in the alignment, one per morphospecies; it counts once.)
    identical_lineages <- ranked$lineage[ranked$distance == 0 &
                                           ranked$n_comparable == min_comparable]
    identical_lineages <-
      identical_lineages[!duplicated(.malavi_bare_name(identical_lineages))]
    if (length(identical_lineages) > 1L) {
      flags <- c(flags, paste0(length(identical_lineages),
                               "_lineages_identical_over_compared_positions"))
    }
  } else if (min_distance <= settings$near_known_distance) {
    flags <- c(flags, "near_known_lineage")
  } else if (min_distance <= settings$divergent_distance) {
    flags <- c(flags, "moderately_divergent_from_known_lineages")
  } else {
    flags <- c(flags, "highly_divergent_from_known_lineages")
  }

  ## ---- site-profile surprise score ----
  profile_score <- .qc_score_site(qchars, site_profile,
                                  rare_freq = settings$rare_base_frequency)
  site_flags <- profile_score$site_flags
  n_invariant_changes     <- sum(site_flags == "invariant_site_change")
  n_unobserved_site_bases <- sum(site_flags == "base_never_observed_at_site")
  n_rare_site_bases       <- sum(site_flags == "rare_base_at_site")
  if (n_invariant_changes > 0)
    flags <- c(flags, paste0(n_invariant_changes, "_changes_at_invariant_sites"))
  if (n_unobserved_site_bases > 0)
    flags <- c(flags, paste0(n_unobserved_site_bases, "_bases_never_observed_at_their_sites"))
  if (n_rare_site_bases > 0)
    flags <- c(flags, paste0(n_rare_site_bases, "_rare_bases_at_sites"))

  ## ---- mutations relative to the nearest lineage ----
  nearest_chars  <- charmat[nearest$index[1], ]
  mutations      <- .qc_annotate_mutations(qchars, nearest_chars, site_profile, code,
                                           window_first = window_first)
  n_mutations       <- nrow(mutations)
  n_nonsynonymous   <- if (n_mutations) sum(mutations$nonsynonymous) else 0L
  n_second_position <- if (n_mutations) sum(mutations$codon_position == 2) else 0L
  n_transversions   <- if (n_mutations) sum(mutations$transversion) else 0L
  if (n_nonsynonymous > 0)
    flags <- c(flags, paste0(n_nonsynonymous, "_nonsynonymous_changes_vs_nearest_lineage"))
  if (n_second_position > 0)
    flags <- c(flags, paste0(n_second_position, "_second_codon_position_changes_vs_nearest_lineage"))
  if (n_transversions > 0)
    flags <- c(flags, paste0(n_transversions, "_transversions_vs_nearest_lineage"))

  ## ---- chimera screen ----
  chimera <- NULL
  chimera_flagged <- FALSE
  if (chimera_check) {
    chimera <- .qc_detect_chimera(qcode, refcode, ref_names,
                                  window = settings$chimera_window,
                                  step = settings$chimera_step,
                                  min_segment = settings$chimera_min_segment)
    ## Two conditions, both meaningful. The delta says two parents explain the query
    ## materially better than any one does; the parent distance says those two parents are
    ## actually distinguishable, so that "switching" between them means something. The old
    ## second condition (parent_switches >= 2) was met by 98.4% of ordinary lineages and
    ## excluded almost nothing -- see the note above .qc_detect_chimera.
    chimera_flagged <- isTRUE(
      chimera$chimera_delta >= settings$chimera_delta_threshold &&
        !is.na(chimera$parent_distance) &&
        chimera$parent_distance >= settings$chimera_min_parent_distance)
    if (chimera_flagged) flags <- c(flags, "possible_chimera_or_mixed_template_pattern")
  }

  ## ---- final call ----
  ## Every value here is one checkable fact about the query, in the order that a
  ## reader should learn them: a stop codon says the sequence or its frame is
  ## wrong and nothing below it is worth reading; an exact match says the query is
  ## already in the reference; a chimera pattern says two lineages explain it
  ## better than one. `no_exact_match` is the residual, and it is a statement
  ## about the reference, not a verdict on the query.
  ##
  ## Version 1.2.0 removed the four calls that were score cutoffs
  ## (plausible_new_lineage, review, strong_warning, possible_error) along with
  ## the score itself; see .lineage_qc_weights() for why. Read the counts.
  if (has_stop_codon) {
    call <- "contains_stop_codon"
  } else if ("exact_match_to_known_lineage" %in% flags) {
    call <- "known_lineage"
  } else if (chimera_flagged) {
    call <- "possible_chimera"
  } else {
    call <- "no_exact_match"
  }

  ## One row of numbers per query. Since 1.2.0 this carries every count the screen
  ## produces rather than a summary of them, so rbind-ing the summaries of many
  ## sequences gives a table you can sort, filter and model directly -- which is
  ## what the composite score was standing in the way of.
  summary <- data.frame(
    call = call,
    nearest_lineage = if (min_comparable == 0L) NA_character_ else nearest$lineage[1],
    nearest_distance = min_distance,
    ## how many positions that distance was measured over: a distance of 0 backed by
    ## 6 comparable positions is a different statement from one backed by 478
    n_comparable = min_comparable,
    n_mutations = n_mutations, n_nonsynonymous = n_nonsynonymous,
    n_second_position_changes = n_second_position,
    n_transversions = n_transversions,
    n_invariant_site_changes = n_invariant_changes,
    n_bases_never_observed = n_unobserved_site_bases,
    n_rare_site_bases = n_rare_site_bases,
    n_stop_codons = n_stop_codons,
    ## how much better two reference lineages explain the query than the best
    ## single one; NA when the chimera screen was not run
    chimera_delta = if (is.null(chimera)) NA_real_ else as.numeric(chimera$chimera_delta),
    stringsAsFactors = FALSE
  )

  ## kept for callers written against the pre-1.2.0 shape; the same numbers are
  ## now in `summary`
  counts <- c(n_invariant_site_changes = n_invariant_changes,
              n_bases_never_observed   = n_unobserved_site_bases,
              n_rare_site_bases        = n_rare_site_bases,
              n_second_position_changes = n_second_position,
              n_transversions          = n_transversions)

  result <- list(summary = summary, call = call,
                 flags = unique(flags), counts = counts,
                 nearest = nearest, mutations = mutations)
  ## only present when more than one lineage is identical (see the nearest-lineage step)
  if (length(identical_lineages) > 1L) result$identical_lineages <- identical_lineages
  ## only present when the frame diagnosis above found a stop-free frame
  ## Both messages can apply: a short query that was placed into the frame may also
  ## translate with stops. Placement comes first because it explains the shape of
  ## everything else in the result.
  msgs <- c(placement_message, frame_message)
  if (length(msgs)) result$message <- paste(msgs, collapse = " ")
  if (details) {
    result$translation <- list(amino_acid_sequence = paste(aa, collapse = ""),
                               n_stop_codons = n_stop_codons,
                               has_stop_codon = has_stop_codon,
                               has_unknown_aa = has_unknown_aa)
    result$site_profile_score <- profile_score
    result$chimera <- chimera
  }
  class(result) <- c("malavi_lineage_qc", class(result))
  result
}

#' @export
print.malavi_lineage_qc <- function(x, ...) {
  cat("MalAvi lineage QC\n")
  cat("  call:                ", x$call, "\n", sep = "")
  if (identical(x$call, "invalid_sequence")) {
    cat("\n", x$message, "\n", sep = "")
  } else {
    s <- x$summary
    cat("  nearest lineage:     ", s$nearest_lineage,
        "  (distance ", s$nearest_distance,
        " over ", s$n_comparable, " comparable positions)\n", sep = "")
    if (!is.null(x$identical_lineages)) {
      cat("                       one of ", length(x$identical_lineages),
          " lineages identical to the query over these\n",
          "                       positions; see $identical_lineages\n", sep = "")
    }
    cat("  mutations vs nearest: ", s$n_mutations,
        "  (", s$n_nonsynonymous, " nonsynonymous, ",
        s$n_second_position_changes, " at 2nd codon position, ",
        s$n_transversions, " transversions)\n", sep = "")
    cat("  unusual for the site: ", s$n_invariant_site_changes,
        " at invariant sites, ", s$n_bases_never_observed,
        " never observed, ", s$n_rare_site_bases, " rare\n", sep = "")
    cat("  stop codons:         ", s$n_stop_codons, "\n", sep = "")
  }
  ## reference provenance stamped by lineage_qc() (attr(x, "malavi_meta"))
  meta <- attr(x, "malavi_meta")
  if (!is.null(meta)) {
    ref <- if (!is.null(meta$malavi_version) && !is.na(meta$malavi_version))
      paste0("MalAvi ", meta$malavi_version) else "custom reference"
    cat("  reference:           ", ref,
        "  (genetic code ", meta$genetic_code,
        ", expected length ", meta$expected_length, " bp)\n", sep = "")
    ## The barcode window, printed only when the result states one other than
    ## 1. lineage_qc() stamps window_first only when it is not 1 (absent means
    ## 1), so a result at window 1 prints exactly as it did in version 1.3.4.
    ## The line uses the package's wording for the window (R/window.R):
    ## "the 478 bp barcode", "frame columns 2-479". The positions the window's
    ## first and last frame columns are shown as come from the package's one
    ## display function, .malavi_position_label(): "positions 1-478".
    window_first <- meta$window_first
    if (!is.null(window_first) && !identical(as.integer(window_first), 1L)) {
      cat("  barcode window:      frame columns ", window_first, "-",
          .MALAVI_FRAME_WIDTH, " (the ", .malavi_window_phrase(window_first),
          ", positions ", .malavi_position_label(window_first, window_first), "-",
          .malavi_position_label(.MALAVI_FRAME_WIDTH, window_first), ")\n", sep = "")
    }
  }
  cat("\nFlags:\n")
  if (length(x$flags) == 0) {
    cat("  none\n")
  } else {
    cat(paste0("  - ", x$flags, collapse = "\n"), "\n")
    ## the reading-frame diagnosis, when there is one, needs the full sentence
    if (!is.null(x$message)) cat("\n", x$message, "\n", sep = "")
  }
  cat("\nNote: these are counts, not a verdict. A sequence can be unusual because it\n",
      "is wrong or because it is new, and nothing here separates the two.\n", sep = "")
  invisible(x)
}
