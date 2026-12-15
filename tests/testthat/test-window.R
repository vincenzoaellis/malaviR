## The barcode window (R/window.R). A release either holds the whole 479-column
## frame (window_first = 1, every bundle up to 2026-09-15) or the 478 bp barcode,
## frame columns 2-479 (window_first = 2). These tests check the window reader,
## the frame formulas, and every place a reading frame is used, at both windows.
## The window_first = 2 paths are run on small fixtures made by cutting frame
## column 1 from 479-column sequences. The sequences are 40 complete lineages of
## release 2026-09-15, kept in fixtures/ so the tests run whatever the bundled
## release is.

## ---- fixtures ---------------------------------------------------------------

## The fixture's complete sequences as an upper-case character matrix with the
## frame's 479 columns (rows named by the alignment names). The file is a plain
## FASTA with one sequence per line, after "##" comment lines.
complete_frame_matrix <- function(n = 40L) {
  lines <- readLines(test_path("fixtures", "frame479_complete40.fasta"))
  lines <- lines[!startsWith(lines, "##")]
  headers <- substring(lines[startsWith(lines, ">")], 2)
  sequences <- lines[!startsWith(lines, ">")]
  m <- do.call(rbind, strsplit(sequences, "", fixed = TRUE))
  rownames(m) <- headers
  m[seq_len(n), , drop = FALSE]
}

## The same sequences cut to the 478 bp barcode: frame column 1 removed.
cut_to_barcode <- function(frame_matrix) frame_matrix[, -1, drop = FALSE]

## A matrix as a named character vector of sequences, the form lineage_qc()
## and friends accept as `reference`.
as_sequences <- function(m) {
  out <- apply(m, 1L, paste, collapse = "")
  names(out) <- rownames(m)
  out
}


## ---- the window reader ------------------------------------------------------

test_that("the bundled release reports its window, and an old bundle reads as window 1", {
  w <- malavi_window()
  expect_named(w, c("window_first", "window_last", "width", "frame_width",
                    "first_full_codon"))
  expect_true(w$window_first %in% c(1L, 2L))
  expect_equal(w$window_last, 479L)
  expect_equal(w$frame_width, 479L)
  expect_equal(w$width, 480L - w$window_first)
  ## the width is the bundled alignment's own width
  expect_equal(ncol(extract_alignment()), w$width)
})

test_that("a bundle without metadata is window 1; metadata are checked against the alignment", {
  frame_aln  <- ape::as.DNAbin(matrix(rep("a", 3 * 479), 3, 479))
  barcode_aln <- ape::as.DNAbin(matrix(rep("a", 3 * 478), 3, 478))
  read_window <- malaviR:::.malavi_bundle_window_first
  ## absent = 1, so every bundle built before 1.4.0 loads as it always did
  expect_identical(read_window(list(alignment = frame_aln)), 1L)
  expect_identical(read_window(list(alignment = frame_aln,
                                    metadata = list(window_first = 1L))), 1L)
  expect_identical(read_window(list(alignment = barcode_aln,
                                    metadata = list(window_first = 2L))), 2L)
  ## a bundle whose metadata and alignment disagree is refused, both ways
  expect_error(read_window(list(alignment = frame_aln,
                                metadata = list(window_first = 2L))), "inconsistent")
  expect_error(read_window(list(alignment = barcode_aln)), "inconsistent")
  ## only 1 and 2 are windows
  expect_error(read_window(list(metadata = list(window_first = 3L))), "must be 1")
  expect_error(read_window(list(metadata = list(window_first = TRUE))), "must be 1")
  expect_error(read_window(list(metadata = list(window_first = NA))), "must be 1")
})

test_that("an explicit window_first is used when it fits the alignment in hand", {
  resolve <- malaviR:::.malavi_resolve_window_first
  ## the bundled alignment, with the matching window
  expect_identical(resolve(1, 479, FALSE, 1L), 1L)
  expect_identical(resolve(2, 478, FALSE, 2L), 2L)
  ## a supplied reference no wider than the window (a 12-column test alignment,
  ## the 478 bp barcode read at window 1 or 2, the 479 bp frame at window 1)
  expect_identical(resolve(1, 12, TRUE, 1L), 1L)
  expect_identical(resolve(2, 12, TRUE, 1L), 2L)
  expect_identical(resolve(2, 478, TRUE, 1L), 2L)
  expect_identical(resolve(1, 478, TRUE, 2L), 1L)
  expect_identical(resolve(1, 479, TRUE, NULL), 1L)
  expect_error(resolve(0, 479, TRUE, 1L), "must be 1")
})

test_that("an explicit window_first that contradicts the alignment is refused", {
  resolve <- malaviR:::.malavi_resolve_window_first
  ## no reference: the bundled alignment's width must be the window's width
  expect_error(resolve(2, 479, FALSE, 1L), "bundled alignment has 479 columns")
  expect_error(resolve(1, 478, FALSE, 2L), "bundled alignment has 478 columns")
  ## a supplied reference wider than the window
  expect_error(resolve(2, 479, TRUE, 1L), "supplied reference has 479 columns")
  expect_error(resolve(1, 480, TRUE, 1L), "supplied reference has 480 columns")
  ## the same through the exported functions, on whatever the bundle is
  other_window <- 3L - malavi_window()$window_first
  expect_error(build_malavi_site_profile(window_first = other_window),
               "Leave `window_first` unset")
  expect_error(lineage_screen(window_first = other_window, studies = FALSE),
               "Leave `window_first` unset")
  expect_error(lineage_qc("ACGT", window_first = other_window),
               "Leave `window_first` unset")
  frame_reference <- as_sequences(complete_frame_matrix(3L))
  expect_error(build_malavi_site_profile(frame_reference, window_first = 2),
               "supplied reference has 479 columns")
})

test_that("a supplied reference without window_first is read by its width", {
  resolve <- malaviR:::.malavi_resolve_window_first
  ## the bundled alignment itself: the bundle's window, silently
  expect_silent(expect_identical(resolve(NULL, 478, FALSE, 2L), 2L))
  expect_silent(expect_identical(resolve(NULL, 479, FALSE, 1L), 1L))
  ## a supplied reference of the bundle's width (a leave-one-out): the bundle's
  ## window, silently
  expect_silent(expect_identical(resolve(NULL, 478, TRUE, 2L), 2L))
  expect_silent(expect_identical(resolve(NULL, 479, TRUE, 1L), 1L))
  ## a width that names the other window: that window, with a message naming it
  expect_message(w <- resolve(NULL, 478, TRUE, 1L),
                 "read as the 478 bp barcode \\(window_first = 2")
  expect_identical(w, 2L)
  expect_message(w <- resolve(NULL, 479, TRUE, 2L),
                 "read as the 479 bp frame \\(window_first = 1")
  expect_identical(w, 1L)
  ## no bundle to compare with (a version that is not bundled): read by width,
  ## with the message
  expect_message(w <- resolve(NULL, 478, TRUE, NULL), "window_first = 2")
  expect_identical(w, 2L)
  ## any other width: frame column 1, with a warning that says to set it
  expect_warning(w <- resolve(NULL, 12, TRUE, 2L), "Set `window_first`")
  expect_identical(w, 1L)
  expect_warning(resolve(NULL, 12, TRUE, 1L), "window_first = 1")
})

test_that("a 478-column reference is read in the barcode's frame on a 479-column bundle", {
  skip_on_cran()
  ## the bundled release is read as a window-1 release here, whatever it is
  local_mocked_bindings(.malavi_window_first = function(version = "latest") 1L)
  frame <- complete_frame_matrix(40L)
  barcode <- as_sequences(cut_to_barcode(frame))
  ## the codon positions start at 2, as at window_first = 2, and a message says so
  expect_message(profile <- build_malavi_site_profile(barcode), "478 bp barcode")
  expect_identical(profile$codon_position[1:4], c(2L, 3L, 1L, 2L))
  expect_identical(profile, build_malavi_site_profile(barcode, window_first = 2))
  ## lineage_qc and lineage_screen read it the same way
  query <- paste(cut_to_barcode(frame)[1, ], collapse = "")
  expect_message(qc <- lineage_qc(query, reference = barcode[-1], chimera_check = FALSE),
                 "478 bp barcode")
  expect_identical(attr(qc, "malavi_meta")$expected_length, 478)
  rownames_fixed <- stats::setNames(barcode, paste0("P_FIX", seq_along(barcode)))
  expect_message(lineage_screen(reference = rownames_fixed, studies = FALSE),
                 "478 bp barcode")
})

test_that("results record the reading frame when it is not window 1", {
  skip_on_cran()
  barcode <- as_sequences(cut_to_barcode(complete_frame_matrix(10L)))
  query <- barcode[[1]]
  ## at window 2 the frame is stamped on lineage_qc() and lineage_screen() results
  qc_2 <- lineage_qc(query, reference = barcode[-1], window_first = 2,
                     chimera_check = FALSE)
  expect_identical(attr(qc_2, "malavi_meta")$window_first, 2L)
  named <- stats::setNames(barcode, paste0("P_FIX", seq_along(barcode)))
  screen_2 <- lineage_screen(reference = named, window_first = 2, studies = FALSE)
  expect_identical(attr(screen_2, "malavi_meta")$window_first, 2L)
  ## at window 1 the element is absent (absent means 1), as in 1.3.4
  frame <- as_sequences(complete_frame_matrix(10L))
  qc_1 <- lineage_qc(frame[[1]], reference = frame[-1], window_first = 1,
                     chimera_check = FALSE)
  expect_null(attr(qc_1, "malavi_meta")$window_first)
})

test_that("print shows the barcode window only when it is not window 1", {
  skip_on_cran()
  barcode <- as_sequences(cut_to_barcode(complete_frame_matrix(10L)))
  ## at window 2 the printed result names the window
  qc_2 <- lineage_qc(barcode[[1]], reference = barcode[-1], window_first = 2,
                     chimera_check = FALSE)
  printed_2 <- capture.output(print(qc_2))
  expect_true(any(grepl(
    "barcode window:      frame columns 2-479 (the 478 bp barcode, positions 1-478)",
    printed_2, fixed = TRUE)))
  ## at window 1 nothing about the window is printed, so the output is the
  ## 1.3.4 layout: one "reference:" line and no "barcode window:" line
  frame <- as_sequences(complete_frame_matrix(10L))
  qc_1 <- lineage_qc(frame[[1]], reference = frame[-1], window_first = 1,
                     chimera_check = FALSE)
  printed_1 <- capture.output(print(qc_1))
  expect_false(any(grepl("barcode window", printed_1, fixed = TRUE)))
  expect_identical(sum(grepl("^  reference:", printed_1)), 1L)
  ## a result whose attribute was dropped prints as window 1, with no window line
  attr(qc_2, "malavi_meta") <- NULL
  expect_false(any(grepl("barcode window", capture.output(print(qc_2)), fixed = TRUE)))
})

test_that("a supplied reference needs no bundled version", {
  ## version is only read for the bundled alignment; a supplied reference with
  ## window_first given, or read by its width, does not need it
  barcode <- as_sequences(cut_to_barcode(complete_frame_matrix(5L)))
  expect_silent(build_malavi_site_profile(barcode, version = "1900-01-01",
                                          window_first = 2))
  expect_message(build_malavi_site_profile(barcode, version = "1900-01-01"),
                 "window_first = 2")
  ## the bundled alignment of a version that is not bundled is still an error
  expect_error(build_malavi_site_profile(version = "1900-01-01"), "not bundled")
})

test_that("lineage_qc refuses a site profile built for another reading frame", {
  skip_on_cran()
  barcode <- as_sequences(cut_to_barcode(complete_frame_matrix(10L)))
  profile_window_2 <- build_malavi_site_profile(barcode, window_first = 2)
  profile_window_1 <- build_malavi_site_profile(barcode, window_first = 1)
  query <- barcode[[1]]
  ## the profile of the window the call uses is accepted
  expect_s3_class(lineage_qc(query, reference = barcode[-1], window_first = 2,
                             site_profile = profile_window_2, chimera_check = FALSE),
                  "malavi_lineage_qc")
  ## a profile whose codon positions are those of the other window is refused
  expect_error(lineage_qc(query, reference = barcode[-1], window_first = 2,
                          site_profile = profile_window_1, chimera_check = FALSE),
               "different reading frame")
  expect_error(lineage_qc(query, reference = barcode[-1], window_first = 1,
                          site_profile = profile_window_2, chimera_check = FALSE),
               "different reading frame")
})

## ---- the formulas -------------------------------------------------------------

test_that("the frame formulas give the expected values at both windows", {
  first_codon <- malaviR:::.malavi_first_full_codon_column
  codon_pos   <- malaviR:::.malavi_codon_position
  ## first full-codon column = ((1 - window_first) mod 3) + 1
  expect_identical(first_codon(1), 1L)
  expect_identical(first_codon(2), 3L)
  ## at window 1 the codon position is the frame-1 rule malaviR always used
  expect_identical(codon_pos(1:479, 1), as.integer(((1:479 - 1) %% 3) + 1))
  ## at window 2 column c is frame column c + 1, so it has that column's codon position
  expect_identical(codon_pos(1:478, 2), codon_pos(2:479, 1))
  expect_identical(codon_pos(1:6, 2), c(2L, 3L, 1L, 2L, 3L, 1L))
  ## the internal QC helper is the same function, window 1 by default
  expect_identical(malaviR:::.qc_codon_position(1:479), codon_pos(1:479, 1))
})

test_that("barcode positions and frame columns convert both ways, and refuse outside the window", {
  to_barcode <- malaviR:::.malavi_barcode_position
  to_frame   <- malaviR:::.malavi_frame_position
  expect_identical(to_barcode(c(1, 200, 479), 1), c(1L, 200L, 479L))
  expect_identical(to_barcode(c(2, 200, 479), 2), c(1L, 199L, 478L))
  expect_identical(to_frame(c(1, 199, 478), 2), c(2L, 200L, 479L))
  expect_identical(to_frame(to_barcode(2:479, 2), 2), 2:479)
  ## frame column 1 has no barcode position in the 478 bp barcode
  expect_error(to_barcode(1, 2), "outside the barcode window")
  expect_error(to_barcode(480, 1), "outside the barcode window")
  expect_error(to_frame(479, 2), "outside 1-478")
  expect_error(to_frame(0, 1), "outside 1-479")
})

## ---- showing a position (positions numbered 1-478) ----------------------------
## Positions in results (site profiles, mutation tables, the placement message)
## are alignment columns, already 1-478 in the barcode; the tests of those are
## below ("the site profile of the cut alignment ...", "lineage_qc on the 478 bp
## barcode ...", "a short query placed ..."), and the printed window line is
## tested above ("print shows the barcode window ..."). These tests cover the
## display function for frame columns and the message that uses it.

test_that("the display label gives barcode positions at both windows, as the JavaScript does", {
  label <- malaviR:::.malavi_position_label
  ## The expected labels are those of positionLabel() in the MalAvi site's
  ## JavaScript barcode window for frame columns 0, 1, 2, 3, 478, 479
  ## and 480, recorded here so the two stay the same.
  columns <- c(0, 1, 2, 3, 478, 479, 480)
  expect_identical(label(columns, 1),
                   c("before position 1", "1", "2", "3", "478", "479",
                     "after position 479"))
  expect_identical(label(columns, 2),
                   c("before position 1", "before position 1", "1", "2", "477", "478",
                     "after position 478"))
  ## inside the window the label is the conversion .malavi_barcode_position() gives
  expect_identical(label(2:479, 2),
                   as.character(malaviR:::.malavi_barcode_position(2:479, 2)))
  expect_identical(label(1:479, 1), as.character(1:479))
  ## integers and doubles alike; a missing value stays missing; empty in, empty out
  expect_identical(label(c(2L, NA_integer_, 479L), 2), c("1", NA, "478"))
  expect_identical(label(integer(0), 2), character(0))
  expect_identical(label(NA, 2), NA_character_)
  ## a fractional column, a non-number, or a window other than 1 or 2 is refused
  expect_error(label(2.5, 2), "whole number")
  expect_error(label("2", 2), "whole number")
  expect_error(label(2, 3), "must be 1")
})

test_that("a run of frame columns is described by the barcode positions it covers", {
  span <- malaviR:::.malavi_barcode_span_words
  expect_identical(span(2, 479, 2), "barcode positions 1-478")
  expect_error(span(c(2, 3), 479, 2))
  expect_error(span(NA, 479, 2))
  expect_identical(span(2, 477, 2), "barcode positions 1-476")
  expect_identical(span(24, 479, 2), "barcode positions 23-478")
  ## frame column 1 is not in the 478 bp barcode: left out of the numbers
  expect_identical(span(1, 479, 2), "barcode positions 1-478")
  expect_identical(span(1, 1, 2), "before the barcode")
  ## at window 1 the frame is the barcode
  expect_identical(span(1, 479, 1), "barcode positions 1-479")
})

test_that("frame_to_malavi names the expected window in barcode positions at window 2 only", {
  ## window 1: the wording of version 1.3.4, unchanged
  expect_warning(frame_to_malavi("ACGT", primer = "haem", window_first = 1),
                 "(478 bp, = frame positions 2-479)", fixed = TRUE)
  ## window 2: the frame columns the primers cover, and the barcode positions
  expect_warning(frame_to_malavi("ACGT", primer = "haem", window_first = 2),
                 "(478 bp, = frame columns 2-479, barcode positions 1-478)", fixed = TRUE)
  expect_warning(frame_to_malavi("ACGT", primer = "leuc", window_first = 2),
                 "(476 bp, = frame columns 2-477, barcode positions 1-476)", fixed = TRUE)
  expect_warning(frame_to_malavi("ACGT", frame_start = 24, frame_end = 479,
                                 window_first = 2),
                 "(456 bp, = frame columns 24-479, barcode positions 23-478)",
                 fixed = TRUE)
  ## a primer window from frame column 1: the barcode positions start at 1
  expect_warning(frame_to_malavi("ACGT", frame_start = 1, frame_end = 479,
                                 window_first = 2),
                 "(479 bp, = frame columns 1-479, barcode positions 1-478)", fixed = TRUE)
  ## the same text when the caller asked for an error
  expect_error(frame_to_malavi("ACGT", primer = "haem", window_first = 2,
                               on_off_length = "error"),
               "frame columns 2-479, barcode positions 1-478", fixed = TRUE)
})

test_that("codon columns at the ends of the alignment come back NA", {
  codon_cols <- malaviR:::.malavi_codon_columns
  ## window 2: positions 1 and 2 belong to a codon whose first base was cut
  expect_identical(codon_cols(1, 2, 478), c(NA, 1L, 2L))
  expect_identical(codon_cols(2, 2, 478), c(NA, 1L, 2L))
  expect_identical(codon_cols(3, 2, 478), 3:5)
  ## both windows: the unfinished last codon (frame columns 478-479)
  expect_identical(codon_cols(478, 2, 478), c(477L, 478L, NA))
  expect_identical(codon_cols(479, 1, 479), c(478L, 479L, NA))
})

## ---- translation ----------------------------------------------------------------

test_that("translating the 478 bp barcode gives the 479 bp translation minus its first codon", {
  skip_on_cran()
  frame <- complete_frame_matrix(40L)
  barcode <- cut_to_barcode(frame)
  code <- malaviR:::.qc_genetic_code_4()
  for (i in seq_len(nrow(frame))) {
    aa_frame   <- malaviR:::.qc_translate(frame[i, ], code, window_first = 1L)
    aa_barcode <- malaviR:::.qc_translate(barcode[i, ], code, window_first = 2L)
    ## 159 codons (frame columns 1-477) and 158 (frame columns 4-477)
    expect_length(aa_frame, 159L)
    expect_identical(aa_barcode, aa_frame[-1])
  }
})

test_that("frame stop counts on the barcode agree with the frame, frame by frame", {
  skip_on_cran()
  frame <- complete_frame_matrix(40L)
  barcode <- cut_to_barcode(frame)
  code <- malaviR:::.qc_genetic_code_4()
  for (i in seq_len(nrow(frame))) {
    stops_frame   <- malaviR:::.qc_frame_stop_counts(frame[i, ], code, window_first = 1L)
    stops_barcode <- malaviR:::.qc_frame_stop_counts(barcode[i, ], code, window_first = 2L)
    ## frames 2 and 3 start at the same frame column in both
    expect_identical(stops_barcode[2:3], stops_frame[2:3])
    ## frame 1 loses only the first codon, which is never a stop in a real lineage
    first_codon <- code[paste(frame[i, 1:3], collapse = "")]
    expect_identical(unname(stops_barcode[1]),
                     unname(stops_frame[1]) - as.integer(identical(unname(first_codon), "*")))
  }
})

## ---- the site profile and lineage_qc ------------------------------------------

test_that("the site profile of the cut alignment is the frame profile without column 1", {
  skip_on_cran()
  frame <- complete_frame_matrix(40L)
  barcode <- cut_to_barcode(frame)
  p_frame   <- build_malavi_site_profile(as_sequences(frame), window_first = 1)
  p_barcode <- build_malavi_site_profile(as_sequences(barcode), window_first = 2)
  expect_equal(nrow(p_barcode), 478L)
  expect_identical(p_barcode$position, 1:478)
  expect_identical(p_barcode$codon_position, p_frame$codon_position[-1])
  dropped <- p_frame[-1, setdiff(names(p_frame), c("position", "codon_position"))]
  rownames(dropped) <- NULL
  expect_equal(p_barcode[, setdiff(names(p_barcode), c("position", "codon_position"))],
               dropped)
})

test_that("lineage_qc on the 478 bp barcode reports the same mutations, one position earlier", {
  skip_on_cran()
  frame <- complete_frame_matrix(40L)
  ## Frame column 1 is cut from the barcode, so a difference there would count in
  ## one window and not the other, and a difference at frame columns 2-3 sits in
  ## a codon that is translated in the frame but not in the barcode (the next
  ## test covers that case). Give every sequence the same first codon.
  frame[, 1:3] <- matrix(frame[1, 1:3], nrow(frame), 3, byrow = TRUE)
  barcode <- cut_to_barcode(frame)
  ## a query: the first sequence with two substitutions, at frame columns 200 and
  ## 301, both away from the first codon; it is held out of the reference
  query_frame <- frame[1, ]
  query_frame[200] <- setdiff(c("A", "G"), query_frame[200])[1]
  query_frame[301] <- setdiff(c("C", "T"), query_frame[301])[1]
  q_frame   <- paste(query_frame, collapse = "")
  q_barcode <- paste(query_frame[-1], collapse = "")
  ref_frame   <- as_sequences(frame[-1, , drop = FALSE])
  ref_barcode <- as_sequences(barcode[-1, , drop = FALSE])

  qc_frame   <- lineage_qc(q_frame, reference = ref_frame, window_first = 1,
                           chimera_check = FALSE, details = TRUE)
  qc_barcode <- lineage_qc(q_barcode, reference = ref_barcode, window_first = 2,
                           chimera_check = FALSE, details = TRUE)
  ## the expected length follows the window
  expect_identical(attr(qc_barcode, "malavi_meta")$expected_length, 478)
  expect_false(any(grepl("wrong_length", qc_barcode$flags)))

  ## same nearest lineage, same counts
  expect_identical(qc_barcode$summary$nearest_lineage, qc_frame$summary$nearest_lineage)
  same_counts <- c("nearest_distance", "n_mutations", "n_nonsynonymous",
                   "n_second_position_changes", "n_transversions", "n_stop_codons")
  expect_equal(qc_barcode$summary[same_counts], qc_frame$summary[same_counts])

  ## the mutations table: the same changes, codons and amino acids; positions are
  ## the barcode's own 1-478 numbering, one less than the frame column
  m_frame <- qc_frame$mutations
  m_barcode <- qc_barcode$mutations
  expect_identical(m_barcode$position, m_frame$position - 1L)
  same_columns <- c("nearest_base", "query_base", "codon_position", "nearest_codon",
                    "query_codon", "nearest_aa", "query_aa", "synonymous")
  expect_identical(m_barcode[same_columns], m_frame[same_columns])

  ## the translation is the frame's without its first codon
  aa_frame   <- qc_frame$translation$amino_acid_sequence
  aa_barcode <- qc_barcode$translation$amino_acid_sequence
  expect_identical(aa_barcode, substring(aa_frame, 2))
})

test_that("a change in the cut first codon is compared but not translated", {
  skip_on_cran()
  barcode <- cut_to_barcode(complete_frame_matrix(40L))
  query <- barcode[1, ]
  query[1] <- setdiff(c("A", "G"), query[1])[1]      # barcode position 1 = frame column 2
  qc <- lineage_qc(paste(query, collapse = ""),
                   reference = as_sequences(barcode[-1, , drop = FALSE]),
                   window_first = 2, chimera_check = FALSE)
  row <- qc$mutations[qc$mutations$position == 1L, ]
  expect_equal(nrow(row), 1L)
  expect_identical(row$codon_position, 2L)
  ## the codon has no first base in the barcode, so it reads as unknown
  expect_true(startsWith(row$query_codon, "NA"))
  expect_identical(row$query_aa, "X")
})

test_that("the frame-shift diagnosis works in the barcode's frame", {
  skip_on_cran()
  barcode <- cut_to_barcode(complete_frame_matrix(40L))
  ## a 477 bp read padded at the wrong end: shifted by one base
  shifted <- paste0(paste(barcode[1, 2:478], collapse = ""), "N")
  qc <- lineage_qc(shifted, reference = as_sequences(barcode[-1, , drop = FALSE]),
                   window_first = 2, chimera_check = FALSE)
  expect_true("contains_stop_codon" %in% qc$flags)
  expect_true("possible_frame_shift_check_padding" %in% qc$flags)
  expect_match(qc$message, "MalAvi 478 bp barcode first")
  ## shifted one base to the left, the read is stop-free in the frame two bases
  ## from the barcode's (frame 3), as the same read is in the 479 bp frame
  expect_match(qc$message, "is stop-free in frame 3\\.")
  ## the correctly placed sequence has no stop and no shift flag
  ok <- lineage_qc(paste(barcode[1, ], collapse = ""),
                   reference = as_sequences(barcode[-1, , drop = FALSE]),
                   window_first = 2, chimera_check = FALSE)
  expect_false("contains_stop_codon" %in% ok$flags)
})

test_that("a short query placed into the 478 bp barcode is described in 1-478 positions", {
  skip_on_cran()
  barcode <- cut_to_barcode(complete_frame_matrix(40L))
  fragment <- paste(barcode[1, 101:400], collapse = "")
  qc <- lineage_qc(fragment, reference = as_sequences(barcode[-1, , drop = FALSE]),
                   window_first = 2, chimera_check = FALSE)
  expect_true("placed_in_malavi_frame" %in% qc$flags)
  expect_match(qc$message, "placed at position 101 of the 478 bp MalAvi window")
})

## ---- lineage_screen -------------------------------------------------------------

test_that("lineage_screen classifies the same singletons on the 478 bp barcode", {
  skip_on_cran()
  frame <- complete_frame_matrix(40L)
  ## Frame columns 1-3 form the codon the cut breaks. Set them to one value in
  ## every sequence so that no singleton sits there; everywhere else the two
  ## windows must classify every singleton identically.
  frame[, 1:3] <- matrix(frame[1, 1:3], nrow(frame), 3, byrow = TRUE)
  rownames(frame) <- paste0("P_FIX", sprintf("%02d", seq_len(nrow(frame))))
  barcode <- cut_to_barcode(frame)
  s_frame   <- lineage_screen(reference = as_sequences(frame), studies = FALSE,
                              window_first = 1)
  s_barcode <- lineage_screen(reference = as_sequences(barcode), studies = FALSE,
                              window_first = 2)
  columns <- c("n_singleton_substitutions", "n_singleton_nonsynonymous",
               "n_singleton_synonymous", "n_singleton_stop")
  expect_identical(s_barcode[columns], s_frame[columns])
  ## the fixture does contain singletons, so the comparison is not empty
  expect_gt(sum(s_frame$n_singleton_substitutions), 0L)
})

test_that("a singleton at barcode position 1 or 2 is counted but not classified", {
  ## a tiny 478-wide fixture is not needed: six columns at window 2 are enough.
  ## Columns 1-2 are the end of a cut codon; columns 3-5 one complete codon.
  seqs <- c(P_A01 = "AAATGG", P_A02 = "AAATGG", P_A03 = "AAATGG", P_A04 = "CAATGG")
  s <- lineage_screen(reference = seqs, studies = FALSE, window_first = 2)
  row <- s[s$lineage == "A04", ]
  expect_identical(row$n_singleton_substitutions, 1L)
  expect_identical(row$n_singleton_nonsynonymous + row$n_singleton_synonymous, 0L)
  ## the same six columns read at window 1 classify it (codon "CAA" against "AAA")
  s1 <- lineage_screen(reference = seqs, studies = FALSE, window_first = 1)
  row1 <- s1[s1$lineage == "A04", ]
  expect_identical(row1$n_singleton_nonsynonymous, 1L)
})

## ---- frame_to_malavi ------------------------------------------------------------

test_that("frame_to_malavi lines ASVs up with the 478 bp barcode at window 2", {
  haem <- paste(rep("A", 478), collapse = "")
  leuc <- paste(rep("C", 476), collapse = "")
  ## window 1: as before
  expect_identical(frame_to_malavi(haem, primer = "haem", window_first = 1),
                   paste0("N", haem))
  expect_identical(frame_to_malavi(leuc, primer = "leuc", window_first = 1),
                   paste0("N", leuc, "NN"))
  ## window 2: the haem ASV is the barcode; the leuc ASV gets its two right Ns
  expect_identical(frame_to_malavi(haem, primer = "haem", window_first = 2), haem)
  expect_identical(frame_to_malavi(leuc, primer = "leuc", window_first = 2),
                   paste0(leuc, "NN"))
  ## a custom window, still given in frame columns
  asv456 <- paste(rep("G", 456), collapse = "")
  framed <- frame_to_malavi(asv456, frame_start = 24, frame_end = 479, window_first = 2)
  expect_identical(nchar(framed), 478L)
  expect_identical(framed, paste0(strrep("N", 22), asv456))
  ## off-length sequences kept as they are, not cut
  expect_warning(kept <- frame_to_malavi("ACGT", primer = "haem", window_first = 2,
                                         on_off_length = "keep"), "not the expected")
  expect_identical(kept, "ACGT")
  expect_error(frame_to_malavi(haem, primer = "haem", window_first = 3), "must be 1")
})

test_that("frame_to_malavi output lines up with the bundled alignment by default", {
  skip_on_cran()
  haem <- paste(rep("A", 478), collapse = "")
  expect_identical(nchar(frame_to_malavi(haem, primer = "haem")),
                   ncol(extract_alignment()))
})

test_that("frame_to_malavi warns when frame_start = 1 loses a base to the 478 bp barcode", {
  asv479 <- paste(rep("T", 479), collapse = "")
  ## at window 1 a window from frame column 1 is kept whole, silently
  expect_silent(full <- frame_to_malavi(asv479, frame_start = 1, frame_end = 479,
                                        window_first = 1))
  expect_identical(full, asv479)
  ## at window 2 frame column 1 is cut, and the lost base is reported
  expect_warning(cut <- frame_to_malavi(asv479, frame_start = 1, frame_end = 479,
                                        window_first = 2), "first 1 base")
  expect_identical(nchar(cut), 478L)
  ## no clean sequence, nothing lost, no warning about it
  expect_warning(frame_to_malavi("ACGT", frame_start = 1, frame_end = 479,
                                 window_first = 2), "not the expected")
})

test_that("frame_to_malavi refuses a reference_length that cannot line up with the 478 bp barcode", {
  asv <- paste(rep("A", 100), collapse = "")
  expect_error(frame_to_malavi(asv, frame_start = 2, frame_end = 101,
                               reference_length = 480, window_first = 2),
               "cannot line up")
  expect_error(frame_to_malavi(asv, frame_start = 2, frame_end = 101,
                               reference_length = 300, window_first = 2),
               "cannot line up")
  ## at window 1 reference_length is free, as it always was
  expect_identical(nchar(frame_to_malavi(asv, frame_start = 2, frame_end = 101,
                                         reference_length = 300, window_first = 1)),
                   300L)
})

test_that("frame_to_malavi refuses reference_length = 478 at window 1", {
  ## frame columns 1-478 would be read by width as the 478 bp barcode
  ## (frame columns 2-479) by lineage_qc() and lineage_screen(), one base out
  ## of frame, so the combination is refused with a message naming the fix
  asv <- paste(rep("A", 100), collapse = "")
  expect_error(frame_to_malavi(asv, frame_start = 2, frame_end = 101,
                               reference_length = 478, window_first = 1),
               "window_first = 2")
  ## the refusal comes before the window check, so a built-in primer that ends
  ## at frame column 479 also gets this message rather than "Invalid window"
  haem <- paste(rep("A", 478), collapse = "")
  expect_error(frame_to_malavi(haem, primer = "haem",
                               reference_length = 478, window_first = 1),
               "reference_length = 478")
  ## the 478 bp result is still available the intended way
  expect_identical(nchar(frame_to_malavi(haem, primer = "haem", window_first = 2)),
                   478L)
})

## ---- the release-build sanity gate ------------------------------------------

test_that("the release-build check accepts the frame at both windows", {
  skip_on_cran()
  frame <- complete_frame_matrix(40L)
  check <- malaviR:::.malavi_release_frame_check
  ok_frame <- check(frame, 1)
  expect_identical(ok_frame$n_complete, 40L)
  expect_identical(unname(ok_frame$with_stop[1]), 0L)
  ## the barcode cut at the right end (frame columns 2-479), read at window 2
  ok_barcode <- check(cut_to_barcode(frame), 2)
  expect_identical(unname(ok_barcode$with_stop[1]), 0L)
  ## a DNAbin is accepted as well as a character matrix
  expect_identical(check(ape::as.DNAbin(tolower(frame)), 1), ok_frame)
})

test_that("the release-build check refuses a FASTA cut at the wrong end", {
  skip_on_cran()
  frame <- complete_frame_matrix(40L)
  check <- malaviR:::.malavi_release_frame_check
  ## frame columns 1-478: 478 columns wide, so width alone would call it the
  ## 478 bp barcode (window_first = 2), but every codon is one base off
  wrong_end <- frame[, -479, drop = FALSE]
  expect_error(check(wrong_end, 2), "cut at the wrong end")
  ## the 479-column frame read as if it started at frame column 2
  expect_error(check(frame, 2), "does not translate")
  ## nothing complete to check
  gappy <- frame
  gappy[, 5] <- "-"
  expect_error(check(gappy, 1), "no complete sequence")
})
