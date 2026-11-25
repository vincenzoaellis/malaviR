## Version 1.4.0 routed every reading-frame computation through the barcode
## window (R/window.R). With a bundle that holds the whole 479-column frame
## (window_first = 1, every bundle up to 2026-09-15) the results must be exactly
## what they were before. Two kinds of check:
##
##   1. The window-aware helpers, at window 1, against the formulas they replaced,
##      written out here as they stood in 1.3.4. These hold for any window-1
##      bundle.
##   2. Numbers computed with malaviR 1.3.4 on the bundled release 2026-09-15,
##      pinned here. They are skipped for any other bundle.
##
## The full comparison made when 1.4.0 was written (25 outputs of the main
## functions captured with 1.3.4 and with 1.4.0, all identical()) is described in
## NEWS.md; these tests keep the part of it that is cheap to repeat.

## ---- 1. the 1.3.4 formulas, at window 1 ------------------------------------------

## .qc_translate() as it stood in 1.3.4: frame 1 from column 1
translate_1_3_4 <- function(qchars, code) {
  n_codons <- length(qchars) %/% 3L
  if (n_codons == 0L) return(character(0))
  idx <- seq_len(n_codons * 3L)
  codons <- apply(matrix(qchars[idx], nrow = 3L), 2L, paste0, collapse = "")
  aa <- unname(code[codons])
  aa[is.na(aa)] <- "X"
  aa
}

## .qc_frame_stop_counts() as it stood in 1.3.4: frame f starts at column f
frame_stops_1_3_4 <- function(qchars, code) {
  counts <- vapply(1:3, function(frame) {
    if (length(qchars) < frame + 2L) return(0L)
    shifted <- qchars[seq.int(frame, length(qchars))]
    sum(translate_1_3_4(shifted, code) == "*")
  }, integer(1))
  names(counts) <- as.character(1:3)
  counts
}

test_that("at window 1 the helpers give the 1.3.4 results on the bundled sequences", {
  skip_on_cran()
  skip_if(malavi_window()$window_first != 1L, "the bundle is not a window-1 bundle")
  chars <- toupper(as.character(extract_alignment()))
  code <- malaviR:::.qc_genetic_code_4()
  ## every 25th sequence, complete or partial, keeps the test quick
  rows <- seq(1L, nrow(chars), by = 25L)
  for (i in rows) {
    expect_identical(malaviR:::.qc_translate(chars[i, ], code),
                     translate_1_3_4(chars[i, ], code))
    expect_identical(malaviR:::.qc_frame_stop_counts(chars[i, ], code),
                     frame_stops_1_3_4(chars[i, ], code))
  }
  ## and on vectors too short to hold a codon in one frame or another
  for (n in 0:5) {
    v <- rep("A", n)
    expect_identical(malaviR:::.qc_translate(v, code), translate_1_3_4(v, code))
    expect_identical(malaviR:::.qc_frame_stop_counts(v, code), frame_stops_1_3_4(v, code))
  }
  ## codon positions: ((position - 1) mod 3) + 1
  expect_identical(build_malavi_site_profile()$codon_position,
                   as.integer(((seq_len(ncol(chars)) - 1L) %% 3L) + 1L))
})

test_that("at window 1 a mutation in the unfinished last codon reads as before", {
  ## 1.3.4 built the codon of the last column from columns 478:480, and column
  ## 480 does not exist, so its base read as NA. The window-aware code gives the
  ## same codon string.
  ## five columns: one complete codon (1-3) and an unfinished one (4-5)
  profile <- data.frame(observed_alleles = rep("ACGT", 5), invariant = FALSE,
                        entropy = 0, stringsAsFactors = FALSE)
  q <- c("A", "A", "A", "C", "T")
  r <- c("A", "A", "A", "C", "A")
  m <- malaviR:::.qc_annotate_mutations(q, r, profile)
  expect_identical(m$query_codon, "CTNA")
  expect_identical(m$nearest_codon, "CANA")
  expect_identical(m$query_aa, "X")
  expect_identical(m$codon_position, 2L)
})

## ---- 2. numbers from 1.3.4 on release 2026-09-15 ----------------------------------

skip_unless_2026_09_15 <- function() {
  skip_on_cran()
  skip_if(malavi_version() != "2026-09-15", "pinned numbers are for release 2026-09-15")
}

test_that("translation of the complete lineages gives the 1.3.4 stop count", {
  skip_unless_2026_09_15()
  chars <- toupper(as.character(extract_alignment()))
  determined <- rowSums(matrix(chars %in% c("A", "C", "G", "T"), nrow(chars)))
  complete <- which(determined == ncol(chars))
  code <- malaviR:::.qc_genetic_code_4()
  stops <- vapply(complete, function(i)
    sum(malaviR:::.qc_translate(chars[i, ], code) == "*"), integer(1))
  expect_identical(length(complete), 2173L)
  expect_identical(sum(stops), 4L)
})

test_that("lineage_screen gives the 1.3.4 singleton totals", {
  skip_unless_2026_09_15()
  all_genera <- lineage_screen()
  expect_equal(nrow(all_genera), 5551L)
  expect_equal(sum(all_genera$seq_length), 2577752)
  expect_equal(colSums(all_genera[c("n_singleton_substitutions", "n_singleton_nonsynonymous",
                                    "n_singleton_synonymous", "n_singleton_stop")]),
               c(n_singleton_substitutions = 219, n_singleton_nonsynonymous = 209,
                 n_singleton_synonymous = 10, n_singleton_stop = 12))
  plasmodium <- lineage_screen(genus = "Plasmodium", studies = FALSE)
  expect_equal(colSums(plasmodium[c("n_singleton_substitutions", "n_singleton_nonsynonymous",
                                    "n_singleton_synonymous", "n_singleton_stop")]),
               c(n_singleton_substitutions = 294, n_singleton_nonsynonymous = 257,
                 n_singleton_synonymous = 36, n_singleton_stop = 9))
})

test_that("lineage_qc gives the 1.3.4 answers and messages", {
  skip_unless_2026_09_15()
  aln <- extract_alignment()
  chars <- toupper(as.character(aln))
  determined <- rowSums(matrix(chars %in% c("A", "C", "G", "T"), nrow(chars)))
  full <- paste(chars[which(determined == ncol(chars))[1], ], collapse = "")  # L_ACAFLA01
  profile <- build_malavi_site_profile()

  ## a substitution at column 200 that makes a stop codon
  mutated <- full
  substr(mutated, 200, 200) <- if (substr(full, 200, 200) == "A") "G" else "A"
  qc <- lineage_qc(mutated, site_profile = profile)
  expect_identical(qc$call, "contains_stop_codon")
  expect_identical(qc$summary$nearest_lineage, "L_ACAFLA01")
  expect_identical(qc$mutations$codon_position, 2L)
  expect_identical(qc$mutations[c("nearest_codon", "query_codon", "nearest_aa", "query_aa")],
                   data.frame(nearest_codon = "TTA", query_codon = "TAA",
                              nearest_aa = "L", query_aa = "*", stringsAsFactors = FALSE))
  expect_identical(attr(qc, "malavi_meta")$expected_length, 479)

  ## a 478 bp read padded at the wrong end: the 1.3.4 diagnosis, word for word
  right_pad <- paste0(substr(full, 2, 479), "N")
  shifted <- lineage_qc(right_pad, site_profile = profile)
  expect_true("possible_frame_shift_check_padding" %in% shifted$flags)
  expect_identical(shifted$message, paste0(
    "The query translates with 16 stop codon(s) in frame 1, but is stop-free in ",
    "frame 3. Two things produce this and the test cannot tell them apart. Either a ",
    "short amplicon was padded on the wrong end -- a handling artifact, and the ",
    "sequence itself is fine -- or there is an indel shifting the reading frame, ",
    "which is a sequencing error and needs the sequence re-read rather than ",
    "re-placed. Check that the sequence is placed in the MalAvi 479 bp frame first ",
    "(see frame_to_malavi); if the stops persist once it is correctly placed, ",
    "suspect an indel."))

  ## a 300 bp fragment placed into the frame: the 1.3.4 placement message
  fragment <- lineage_qc(substr(full, 101, 400), site_profile = profile)
  expect_identical(fragment$message, paste0(
    "The query is 300 bp and was placed at frame position 101 of the 479 bp MalAvi ",
    "window (100 position(s) before it, 79 after) before screening. Those positions ",
    "are scored as unknown, not as differences. A partial barcode is ordinary -- ",
    "most MalAvi lineages are one."))
})
