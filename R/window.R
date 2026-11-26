## The barcode window of a bundled MalAvi release, and the reading-frame
## arithmetic that depends on it.
##
## Two widths are involved.
##
##   * The FRAME is 479 columns: cytochrome b gene positions 235-713. Reading
##     frame 1 starts at frame column 1, so frame column 1 is codon position 1.
##     The frame is a fixed property of the barcode and is never a setting.
##   * The WINDOW is the part of the frame a release ships. Releases up to
##     2026-09-15 ship the whole frame (window_first = 1, 479 columns). From the
##     next edition the window is frame columns 2-479 (window_first = 2, 478
##     columns, numbered 1-478): frame column 1 is the last base of the forward
##     primer and is no longer part of the barcode.
##
## malaviR works directly on the columns of the alignment it is given, so the
## position it reports for column c is c: 1-479 for an old bundle, 1-478 for a
## bundle cut to the 478 bp window. The one thing that moves with the window is
## the reading frame. Column c of the window is frame column c + window_first - 1,
## so its codon position is ((c + window_first - 2) mod 3) + 1, and the first
## column that starts a complete codon is ((1 - window_first) mod 3) + 1. At
## window_first = 2 that is column 3 (frame column 4); columns 1 and 2 are the
## second and third bases of a codon whose first base was cut.
##
## The MalAvi curation pipeline uses the same window and the same position
## conversion (.malavi_barcode_position() and .malavi_frame_position() below).
## A frame column shown to a person goes through .malavi_position_label(), the
## package's one display function; alignment columns need no conversion.
##
## A bundle states its window in bundle$metadata$window_first. A bundle without
## that element is read as window_first = 1, so every bundle built before the
## window existed loads and behaves exactly as before.

## Width of the frame, in columns. Not configurable.
.MALAVI_FRAME_WIDTH <- 479L

## The only values window_first may take: 1 (the whole frame) or 2 (the 478 bp
## barcode). Anything else is refused rather than guessed at.
.MALAVI_ALLOWED_WINDOW_FIRST <- c(1L, 2L)

## Check one window_first value and return it as an integer. A logical (TRUE
## would otherwise become 1), a missing value, a vector, or a number outside
## 1-2 is refused with a message naming the value.
.malavi_check_window_first <- function(window_first) {
  if (is.logical(window_first) || !is.numeric(window_first) ||
      length(window_first) != 1L || is.na(window_first) ||
      !(window_first %in% .MALAVI_ALLOWED_WINDOW_FIRST)) {
    stop("`window_first` must be 1 (the 479 bp frame) or 2 (the 478 bp barcode); got ",
         paste(deparse(window_first), collapse = " "), ".", call. = FALSE)
  }
  as.integer(window_first)
}

## Number of columns in the window: 479 at window_first = 1, 478 at 2.
.malavi_window_width <- function(window_first) {
  .MALAVI_FRAME_WIDTH - .malavi_check_window_first(window_first) + 1L
}

## The window_first a release bundle states. `bundle` is the list stored in
## inst/extdata/malavi_db_<date>.rds. No metadata means window_first = 1 (every
## bundle built before 1.4.0). When the bundle carries an alignment, its width
## must be the window's width: a bundle that says 2 but carries 479 columns (or
## the reverse) is inconsistent, and is refused rather than read one way or the
## other.
.malavi_bundle_window_first <- function(bundle) {
  stated <- bundle$metadata$window_first
  window_first <- if (is.null(stated)) 1L else .malavi_check_window_first(stated)
  if (!is.null(bundle$alignment)) {
    n_columns <- ncol(bundle$alignment)
    if (!identical(as.integer(n_columns), .malavi_window_width(window_first))) {
      stop("The bundled release is inconsistent: its metadata give window_first = ",
           window_first, " (a ", .malavi_window_width(window_first),
           "-column barcode) but its alignment has ", n_columns,
           " columns. Reinstall malaviR.", call. = FALSE)
    }
  }
  window_first
}

## Window values already read, keyed by bundle file path. The bundled files do
## not change while a session runs, and lineage_qc() asks for the window on every
## call, so reading the bundle once per session is enough.
.malavi_window_cache <- new.env(parent = emptyenv())

## The window_first of a bundled release, by version ("latest" or a date tag).
.malavi_window_first <- function(version = "latest") {
  path <- .malavi_file(version, "malavi_db_")
  if (is.null(.malavi_window_cache[[path]])) {
    .malavi_window_cache[[path]] <- .malavi_bundle_window_first(readRDS(path))
  }
  .malavi_window_cache[[path]]
}

## The window_first to use for a computation, in this order:
##   1. `window_first` given explicitly by the caller: checked, then checked
##      against the alignment in hand. With no reference supplied the bundled
##      alignment is used, so its width must be the window's width (479 at
##      window_first = 1, 478 at 2). A supplied reference may be narrower than
##      the window (a small test alignment, say) but not wider: a reference wider
##      than the window cannot start at that frame column. Either contradiction
##      is refused, because accepting it would translate every codon in the
##      wrong frame without saying so.
##   2. No reference supplied (the bundled alignment is used): the bundle's own
##      window_first.
##   3. A reference supplied by the caller, read by its width:
##        * the bundle's width (for example the bundled alignment with one
##          lineage held out): the bundle's window_first, silently;
##        * otherwise 478 columns: the 478 bp barcode, window_first = 2, with a
##          message naming the frame assumed;
##        * otherwise 479 columns: the whole frame, window_first = 1, with a
##          message naming the frame assumed;
##        * any other width: window_first = 1 (the reading frame starts at its
##          first column, as every supplied reference was read before 1.4.0),
##          with a warning that names the frame assumed and says to set
##          `window_first`.
##      Because a bundle's width always matches its window (checked by
##      .malavi_bundle_window_first()), the width rule gives the same answer as
##      the bundle whenever the two widths agree; the bundle only decides whether
##      the reader is told.
## `bundled_window_first` is the bundle's value, or NULL when no bundle needs to
## be (or can be) read: a supplied reference together with a `version` that is
## not bundled. It is an argument so that the rule can be tested without a
## bundle of each kind.
.malavi_resolve_window_first <- function(window_first, n_columns, reference_supplied,
                                         bundled_window_first) {
  n_columns <- as.integer(n_columns)

  ## ---- 1. an explicit value: check it against the alignment in hand ----
  if (!is.null(window_first)) {
    window_first <- .malavi_check_window_first(window_first)
    window_width <- .malavi_window_width(window_first)
    if (!reference_supplied && n_columns != window_width) {
      stop("`window_first = ", window_first, "` describes a ", window_width,
           "-column alignment (the ", .malavi_window_phrase(window_first),
           "), but the bundled alignment has ", n_columns, " columns. Leave ",
           "`window_first` unset to use the bundled release's own window.",
           call. = FALSE)
    }
    if (reference_supplied && n_columns > window_width) {
      stop("`window_first = ", window_first, "` describes an alignment of at most ",
           window_width, " columns (the ", .malavi_window_phrase(window_first),
           "), but the supplied reference has ", n_columns, " columns.",
           call. = FALSE)
    }
    return(window_first)
  }

  ## ---- 2. the bundled alignment: the bundle says ----
  if (!reference_supplied) return(.malavi_check_window_first(bundled_window_first))

  ## ---- 3. a supplied reference: read by its width ----
  bundled_width <- if (is.null(bundled_window_first)) NA_integer_ else
    .malavi_window_width(bundled_window_first)
  ## the bundled alignment's own width (a leave-one-out, for example): silent
  if (identical(n_columns, bundled_width)) {
    return(.malavi_check_window_first(bundled_window_first))
  }
  ## a width that names a window: use that window, and say so
  if (n_columns %in% c(478L, 479L)) {
    assumed <- if (n_columns == 478L) 2L else 1L
    message("The supplied reference is ", n_columns, " columns wide, so it is read ",
            "as the ", .malavi_window_phrase(assumed), " (window_first = ", assumed,
            ": frame columns ", assumed, "-", .MALAVI_FRAME_WIDTH, ", first complete ",
            "codon at column ", .malavi_first_full_codon_column(assumed), "). Set ",
            "`window_first` to read it otherwise.")
    return(assumed)
  }
  ## any other width: the pre-1.4.0 reading, with a warning
  warning("The supplied reference is ", n_columns, " columns wide, which is neither ",
          "the 479 bp frame nor the 478 bp barcode. It is read with the reading frame ",
          "starting at its first column (window_first = 1). Set `window_first` to ",
          "the frame column the reference starts at (1 or 2).", call. = FALSE)
  1L
}

## The window_first for a computation on `n_columns` columns, reading the
## bundled release only when the rule above needs it: when no reference is
## supplied (the bundled alignment is the one in use), and when a supplied
## reference comes without `window_first` (its width is compared with the
## bundle's, to decide whether to say which frame was assumed). A supplied
## reference with an explicit `window_first` needs no bundle, so `version` is
## not consulted and a version that is not bundled does not stop the call; one
## without `window_first` and with a version that is not bundled is read by its
## width alone.
.malavi_window_for <- function(window_first, n_columns, reference_supplied, version) {
  bundled_window_first <- NULL
  if (!reference_supplied) {
    bundled_window_first <- .malavi_window_first(version)
  } else if (is.null(window_first) && !is.na(.malavi_resolve_version(version))) {
    bundled_window_first <- .malavi_window_first(version)
  }
  .malavi_resolve_window_first(window_first, n_columns = n_columns,
                               reference_supplied = reference_supplied,
                               bundled_window_first = bundled_window_first)
}

## The first column of the window that starts a complete codon:
## ((1 - window_first) mod 3) + 1. Column 1 at window_first = 1, column 3 at 2.
## R's %% returns a non-negative result for a positive divisor, so (1 - 2) %% 3
## is 2, as the formula needs.
.malavi_first_full_codon_column <- function(window_first) {
  window_first <- .malavi_check_window_first(window_first)
  ((1L - window_first) %% 3L) + 1L
}

## Codon position (1, 2 or 3) of window column(s) `column`:
## ((column + window_first - 2) mod 3) + 1. At window_first = 1 this is
## ((column - 1) mod 3) + 1, the frame-1 rule malaviR has always used.
.malavi_codon_position <- function(column, window_first) {
  window_first <- .malavi_check_window_first(window_first)
  as.integer(((column + window_first - 2L) %% 3L) + 1L)
}

## The three window columns of the codon that contains window column `column`,
## in order. A column outside 1..n_columns (the cut first codon at
## window_first = 2, or the unfinished last codon) is returned as NA, so a caller
## that indexes a base vector with the result gets NA for the missing base
## instead of an indexing error.
.malavi_codon_columns <- function(column, window_first, n_columns) {
  codon_start <- column - (.malavi_codon_position(column, window_first) - 1L)
  columns <- codon_start:(codon_start + 2L)
  columns[columns < 1L | columns > n_columns] <- NA_integer_
  columns
}

## The barcode position shown to a person for frame column `frame_column`
## (in the 478 bp barcode, positions are numbered 1-478). This and
## .malavi_frame_position() are the package's one definition of the conversion;
## frame_to_malavi() uses .malavi_frame_position() to find where the barcode
## starts, and the tests check that the two invert each other.
## barcode position = frame column - (window_first - 1). A frame column outside
## the window has no barcode position and is refused.
.malavi_barcode_position <- function(frame_column, window_first) {
  window_first <- .malavi_check_window_first(window_first)
  if (any(is.na(frame_column)) || any(frame_column < window_first) ||
      any(frame_column > .MALAVI_FRAME_WIDTH)) {
    stop("Frame column(s) outside the barcode window (", window_first, "-",
         .MALAVI_FRAME_WIDTH, ") have no barcode position.", call. = FALSE)
  }
  as.integer(frame_column - (window_first - 1L))
}

## The frame column of barcode position `barcode_position` (1..window width):
## the inverse of .malavi_barcode_position().
.malavi_frame_position <- function(barcode_position, window_first) {
  window_first <- .malavi_check_window_first(window_first)
  width <- .malavi_window_width(window_first)
  if (any(is.na(barcode_position)) || any(barcode_position < 1L) ||
      any(barcode_position > width)) {
    stop("Barcode position(s) outside 1-", width, ".", call. = FALSE)
  }
  as.integer(barcode_position + (window_first - 1L))
}

## ---- showing a position to a person ------------------------------------------
##
## The one function malaviR uses to SHOW a frame column to a person (positions
## numbered 1-478 in the 478 bp barcode). It is used only where a message or a
## printed result names a frame column; stored and computed indices are never
## passed through it.
##
## Only frame columns need it. The columns of the bundled alignment, and every
## position in a result computed from it (site profiles, mutation tables, the
## placement in lineage_qc()), are already the numbers to show: at window 1 the
## alignment is the whole frame, so column c is frame position c, the numbering
## of every release through 2026-09-15; at window 2 the alignment is the 478 bp
## barcode, so column c is barcode position c. The frame columns a person still
## meets are the `frame_start`/`frame_end` of frame_to_malavi(), which describe
## where primers bind and so stay on the 479-column frame.
##
## It matches positionLabel() of the MalAvi site's JavaScript
## barcode window, column for column, at both windows:
##   * a frame column inside the window: its barcode position, as text
##     (frame column - (window_first - 1); at window 1 the column itself);
##   * a frame column before the window (frame column 1 at window 2, or 0 or
##     less at either window): "before position 1";
##   * a frame column after the window (480 or more): "after position N", N the
##     window's width (478 or 479).
## A label rather than a number for a column outside the window, so that no
## message can show a frame column as if it were a barcode position.
## .malavi_barcode_position() above is the conversion it rests on.
## Vectorized. A missing value gives NA; a value that is not a whole number is
## refused, since a fractional column is a bug in the caller.
.malavi_position_label <- function(frame_column, window_first) {
  window_first <- .malavi_check_window_first(window_first)
  width <- .malavi_window_width(window_first)
  if (is.logical(frame_column) && all(is.na(frame_column))) {
    frame_column <- as.numeric(frame_column)   # a bare NA is a missing value
  }
  if (!is.numeric(frame_column) ||
      any(!is.na(frame_column) & frame_column != round(frame_column))) {
    stop("A frame column must be a whole number; got ",
         paste(deparse(frame_column), collapse = " "), ".", call. = FALSE)
  }
  labels <- rep(NA_character_, length(frame_column))
  known  <- !is.na(frame_column)
  inside <- known & frame_column >= window_first & frame_column <= .MALAVI_FRAME_WIDTH
  before <- known & frame_column < window_first
  after  <- known & frame_column > .MALAVI_FRAME_WIDTH
  labels[inside] <- as.character(.malavi_barcode_position(frame_column[inside],
                                                          window_first))
  labels[before] <- "before position 1"
  labels[after]  <- paste0("after position ", width)
  labels
}

## A run of frame columns first_column-last_column in words, as the barcode
## positions it covers: "barcode positions a-b" for the part of the run inside
## the window (a and b from .malavi_position_label()), or, for a run wholly
## outside the window, "before the barcode" / "past the end of the barcode".
## Columns of the run that lie outside the window are left out of the numbers;
## the caller says separately when they matter (frame_to_malavi() warns that
## frame column 1 is cut). Used by messages that name a frame-column span.
.malavi_barcode_span_words <- function(first_column, last_column, window_first) {
  ## One run only: both ends single, known whole numbers.
  stopifnot(length(first_column) == 1, length(last_column) == 1,
            !is.na(first_column), !is.na(last_column))
  window_first <- .malavi_check_window_first(window_first)
  start <- max(first_column, window_first)
  stop_at <- min(last_column, .MALAVI_FRAME_WIDTH)
  if (start > stop_at) {
    if (last_column < window_first) return("before the barcode")
    return("past the end of the barcode")
  }
  paste0("barcode positions ", .malavi_position_label(start, window_first), "-",
         .malavi_position_label(stop_at, window_first))
}

## ---- the release-build sanity gate ------------------------------------------
##
## data-raw/process_release.R chooses window_first from the width of the release
## FASTA alone (479 -> 1, 478 -> 2). Width cannot tell a 478-column FASTA cut at
## the right end (frame columns 2-479) from one cut at the wrong end (frame
## columns 1-478); the second, written as window_first = 2, would put every codon
## one base out of frame. Translation can tell them apart, so the build calls
## this check before it saves the bundle.
##
## The rule. Only complete sequences are used (every column A, C, G or T), since
## a gap or N inside a codon translates as unknown and says nothing. Each one is
## translated in the chosen reading frame (frame 1 of .qc_frame_stop_counts() at
## the chosen window_first) and in the two frames one and two bases from it
## (frames 2 and 3). For each frame the check counts the sequences with at least
## one stop codon. A protein-coding barcode read in its own frame has stops only
## in the rare sequence with an error, while a frame shifted by one or two bases
## meets a stop within a few dozen codons in almost every sequence. The baseline
## is the smaller of the two shifted-frame counts, and the chosen frame is
## accepted only when its count is below that baseline: the reading frame must
## be the frame with the fewest stop-carrying sequences. No numeric threshold is
## set by hand. On release 2026-09-15 (479 columns, window_first = 1) 4 of the
## 2,173 complete sequences have a stop in the chosen frame and all 2,173 have
## one in each shifted frame. The same alignment cut at the wrong end (frame
## columns 1-478) and read as window_first = 2 fails by the same margin: all
## 2,208 of its complete sequences have a stop in the chosen frame, and 4 in the
## frame shifted by one base, which is the true one.
##
## `alignment` is a DNAbin matrix or an upper- or lower-case character matrix
## (rows = sequences). Returns, invisibly, the three counts and the number of
## complete sequences; stops with a message when the check fails or when there
## is no complete sequence to check.
.malavi_release_frame_check <- function(alignment, window_first) {
  window_first <- .malavi_check_window_first(window_first)
  ## ape's method is named explicitly so the check also works when the file is
  ## sourced outside the package (as data-raw/process_release.R does)
  chars <- if (inherits(alignment, "DNAbin")) ape::as.character.DNAbin(alignment) else
    alignment
  chars <- toupper(as.matrix(chars))
  ## complete sequences only: every column a called base
  called <- matrix(chars %in% c("A", "C", "G", "T"), nrow = nrow(chars))
  complete_rows <- which(rowSums(called) == ncol(chars))
  if (length(complete_rows) == 0L) {
    stop("The release alignment has no complete sequence, so its reading frame ",
         "cannot be checked.", call. = FALSE)
  }
  ## for each complete sequence, the number of stops in each of the three frames
  code <- .qc_genetic_code_4()
  stops <- vapply(complete_rows, function(i)
    .qc_frame_stop_counts(chars[i, ], code, window_first = window_first), integer(3))
  ## sequences with at least one stop, per frame (rows of `stops` are frames 1-3)
  with_stop <- as.integer(rowSums(stops > 0L))
  names(with_stop) <- c("chosen_frame", "shifted_by_1", "shifted_by_2")
  baseline <- min(with_stop[2:3])
  if (with_stop[["chosen_frame"]] >= baseline) {
    stop(sprintf(paste0(
      "The release alignment does not translate in the reading frame of window_first ",
      "= %d: of %d complete sequences, %d have a stop codon in that frame, against %d ",
      "and %d in the frames shifted by one and two bases. A %d-column FASTA may have ",
      "been cut at the wrong end of the frame."),
      window_first, length(complete_rows), with_stop[[1]], with_stop[[2]],
      with_stop[[3]], ncol(chars)), call. = FALSE)
  }
  invisible(list(n_complete = length(complete_rows), with_stop = with_stop))
}

## Words used in messages that describe the window, so a message about a
## 479-column bundle reads as it always has and one about a 478-column bundle
## speaks of the barcode and its 1-478 positions.
.malavi_window_phrase <- function(window_first) {
  if (.malavi_check_window_first(window_first) == 1L) "479 bp frame" else "478 bp barcode"
}
.malavi_position_word <- function(window_first) {
  if (.malavi_check_window_first(window_first) == 1L) "frame position" else "position"
}

#' The barcode window of the bundled MalAvi release
#'
#' Reports which part of the cytochrome \emph{b} barcode frame the bundled
#' release contains, and where the reading frame starts in it.
#'
#' The MalAvi barcode frame is 479 columns long (cyt \emph{b} gene positions
#' 235-713), and translation in reading frame 1 starts at its first column.
#' Releases up to 2026-09-15 contain the whole frame. From the next edition a
#' release contains frame columns 2-479, a 478 bp barcode whose positions are
#' numbered 1-478: the first frame column is the last base of the forward primer.
#' Because that removes one base from the start, the first complete codon then
#' begins at barcode position 3, and barcode position \code{p} has codon
#' position \code{((p + window_first - 2) mod 3) + 1}.
#'
#' The functions that translate or classify codons
#' (\code{\link{lineage_qc}}, \code{\link{build_malavi_site_profile}},
#' \code{\link{lineage_screen}}) and \code{\link{frame_to_malavi}} read the
#' window from the bundled release, so their positions are always the columns of
#' the alignment \code{\link{extract_alignment}} returns.
#'
#' @param version MalAvi release to read, as a date string or \code{"latest"}
#'   (default).
#' @return A list with \code{window_first} (the first frame column in the
#'   release: 1 or 2), \code{window_last} (always 479), \code{width} (the number
#'   of columns in the bundled alignment: 479 or 478), \code{frame_width} (always
#'   479), and \code{first_full_codon} (the first alignment column that starts a
#'   complete codon: 1 or 3).
#' @seealso \code{\link{extract_alignment}}, \code{\link{frame_to_malavi}}
#' @examples
#' malavi_window()
#' @export
malavi_window <- function(version = "latest") {
  window_first <- .malavi_window_first(version)
  list(window_first     = window_first,
       window_last      = .MALAVI_FRAME_WIDTH,
       width            = .malavi_window_width(window_first),
       frame_width      = .MALAVI_FRAME_WIDTH,
       first_full_codon = .malavi_first_full_codon_column(window_first))
}
