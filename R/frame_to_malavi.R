#' Place primer-trimmed ASVs into the MalAvi barcode frame
#'
#' Pads fully primer-trimmed amplicon sequence variants (ASVs) into the MalAvi
#' barcode expected by \code{\link{lineage_qc}}: the 479 bp frame for a release
#' that contains the whole frame, the 478 bp barcode (frame columns 2-479) for a
#' release cut to it (see \code{\link{malavi_window}}). The MalAvi cyt \emph{b}
#' barcode frame is the same length for all haemosporidian genera, but different
#' primer pairs bracket different sub-windows of it, so a clean primer-trimmed
#' ASV is \strong{not} the same length for every assay. This function is
#' parameterized by the sub-window the primers cover, so it works for any MalAvi
#' cyt \emph{b} primer set, not just the two built in.
#'
#' The covered window is given as 1-based inclusive columns of the 479 bp
#' reference frame (\code{frame_start}, \code{frame_end}), the numbering of the
#' primer-frame reference, whatever the release. In the 478 bp barcode frame
#' column \code{c} is barcode position \code{c - 1}, so frame columns 2-479 are
#' barcode positions 1-478; messages about the window give both numbers.
#' Everything outside the covered window falls under a primer footprint and is padded with \code{pad_char} (\code{"N"} by
#' default), which \code{lineage_qc()} treats as missing.
#' Bases under the primer footprint come from the primer, not the template, and
#' so are genuinely unobservable from these amplicons; representing them as
#' \code{N} is the honest placement (do not retain the primer bases). The
#' \code{N}s this function introduces therefore mark positions that were
#' \strong{not observed} because they fall outside the sequenced assay window --
#' they are not biological ambiguity calls, and downstream
#' \code{\link{lineage_qc}} treats them as missing (not as mismatches).
#'
#' Two primer sets are built in as shortcuts (supply \code{primer = }):
#' \describe{
#'   \item{\code{"haem"} (HaemF / HaemR2)}{covers frame columns \strong{2-479}
#'     (barcode positions 1-478; clean ASV 478 bp); pad 1 \code{N} on the left.}
#'   \item{\code{"leuc"} (HaemFL / HaemR2L)}{covers frame columns \strong{2-477}
#'     (barcode positions 1-476; clean ASV 476 bp); the leuc reverse primer binds two bases further into
#'     the barcode, so pad 1 \code{N} left and 2 \code{N} right.}
#' }
#' When the release is cut to the 478 bp barcode (\code{window_first = 2}), the
#' padded sequence is returned without frame column 1, so it is 478 bp and lines
#' up with the bundled alignment: a \code{"haem"} ASV then needs no padding at
#' all, and a \code{"leuc"} ASV gets only the two \code{N}s on the right. A
#' primer window that includes frame column 1 loses that base, which is not part
#' of the barcode, with a warning.
#'
#' For any other primer set, leave \code{primer = NULL} and pass the window
#' explicitly with \code{frame_start} / \code{frame_end}. The window must be
#' determined from the primers' actual binding positions (in-silico PCR against
#' reference mtDNA + mapping onto the cyt \emph{b} CDS); this function does not
#' infer it.
#'
#' Only ASVs of the expected clean length (\code{frame_end - frame_start + 1})
#' are framed. Anything else (including a sequence that is already the full
#' reference length) is treated as off-length: such sequences are typically
#' indels, chimeras, or off-target product and should be placed manually with
#' \code{\link{blast_malavi}} rather than forced into the frame -- forcing a
#' wrong-length sequence into the frame shifts its reading frame and produces
#' spurious stop codons in the codon-aware QC.
#'
#' @param seqs Character vector of fully primer-trimmed ASV sequences (any case;
#'   whitespace is stripped). Names, if present, are preserved on the output.
#' @param primer Optional built-in primer set: \code{"haem"} or \code{"leuc"}.
#'   Supply this \strong{or} \code{frame_start}/\code{frame_end}, not both. If
#'   \code{NULL} (default), the window must be given explicitly.
#' @param frame_start,frame_end 1-based inclusive columns, in the 479 bp
#'   reference frame (not barcode positions), of the first and last template base the primers leave intact (i.e.
#'   the sub-window the clean ASV occupies). Required when \code{primer} is
#'   \code{NULL}.
#' @param reference_length Length of the MalAvi reference frame (default 479).
#'   With \code{window_first = 2} it must be 479, since the 478 bp barcode is
#'   frame columns 2-479. With \code{window_first = 1} it may not be 478: that
#'   would give frame columns 1-478, which \code{\link{lineage_qc}} and
#'   \code{\link{lineage_screen}} read by width as the 478 bp barcode (frame
#'   columns 2-479), one base out of frame. Use \code{window_first = 2} for a
#'   478 bp result.
#' @param on_off_length How to handle ASVs that are not the expected clean
#'   length: \code{"set_na"} (default) returns \code{NA} for them (so the caller
#'   can drop them and screen only the framed ones, and report the rest as
#'   off-length); \code{"error"} stops; \code{"keep"} returns the original
#'   sequence, upper-cased and stripped of whitespace but not padded. An
#'   \code{NA} element is always returned as \code{NA}, with a warning, whatever
#'   this is set to: a missing sequence is missing rather than off-length.
#' @param pad_char Single character used for padding (default \code{"N"}).
#' @param window_first The first frame column of the barcode the result should
#'   line up with: 1 (the whole 479 bp frame) or 2 (the 478 bp barcode).
#'   \code{NULL} (the default) takes it from the newest bundled release.
#' @return A character vector the same length as \code{seqs}: each clean ASV
#'   padded to \code{reference_length} bp and then cut to start at frame column
#'   \code{window_first} (479 bp or 478 bp), off-length ASVs handled per
#'   \code{on_off_length}. Off-length ASVs trigger a warning (or error) giving
#'   their count and the expected clean length.
#' @seealso \code{\link{lineage_qc}},
#'   \code{\link{blast_malavi}}
#' @examples
#' ## built-in haem assay (clean ASV 478 bp) -> 479 bp frame: 1 N on the left,
#' ## none on the right (covers frame columns 2-479, barcode positions 1-478)
#' haem_asv <- paste(rep("A", 478), collapse = "")
#' framed_h <- frame_to_malavi(haem_asv, primer = "haem", window_first = 1)
#' nchar(framed_h)          # 479
#' substr(framed_h, 1, 3)   # "NAA": the single left-pad N, then template
#'
#' ## built-in leuc assay (clean ASV 476 bp) -> 479 bp frame: 1 N left, 2 N right
#' leuc_asv <- paste(rep("A", 476), collapse = "")
#' framed <- frame_to_malavi(leuc_asv, primer = "leuc", window_first = 1)
#' nchar(framed)            # 479
#' substr(framed, 478, 479) # "NN": the two right-pad Ns
#'
#' ## the same leuc ASV lined up with the 478 bp barcode: only the two right Ns
#' framed_478 <- frame_to_malavi(leuc_asv, primer = "leuc", window_first = 2)
#' nchar(framed_478)        # 478
#'
#' ## an arbitrary primer set covering frame columns 24-479 (barcode positions
#' ## 23-478; clean ASV 456 bp), lined up with the bundled release
#' asv456 <- paste(rep("C", 456), collapse = "")
#' frame_to_malavi(asv456, frame_start = 24, frame_end = 479)
#' @export
frame_to_malavi <- function(seqs,
                            primer = NULL,
                            frame_start = NULL,
                            frame_end = NULL,
                            reference_length = 479L,
                            on_off_length = c("set_na", "error", "keep"),
                            pad_char = "N",
                            window_first = NULL) {
  on_off_length <- match.arg(on_off_length)
  ## The barcode the result must line up with (R/window.R): given, or the newest
  ## bundled release's. Checked here, before any work, so a bad value fails fast.
  window_first <- if (is.null(window_first)) .malavi_window_first("latest") else
    .malavi_check_window_first(window_first)
  if (!is.character(seqs))
    stop("`seqs` must be a character vector of ASV sequences.", call. = FALSE)
  ## a two-character pad would make every framed sequence the wrong length, and
  ## nothing downstream would say why
  if (!is.character(pad_char) || length(pad_char) != 1L || nchar(pad_char) != 1L)
    stop("`pad_char` must be a single character.", call. = FALSE)
  reference_length <- as.integer(reference_length)
  ## At window_first = 1 a 478 bp reference_length would give frame columns
  ## 1-478. A 478-column alignment passed to lineage_qc() or lineage_screen() as
  ## `reference` is read by its width as the 478 bp barcode (frame columns
  ## 2-479), so every codon class would be one base out of frame. The
  ## combination is refused, before the window is checked, so this is the
  ## message the caller sees. A 478 bp result is had with window_first = 2 and
  ## the default reference_length = 479.
  if (window_first == 1L && !is.na(reference_length) && reference_length == 478L) {
    stop(paste0("`reference_length = 478` with window_first = 1 gives frame columns ",
                "1-478, which lineage_qc() and lineage_screen() would read as the ",
                "478 bp barcode (frame columns 2-479), one base out of frame. For the ",
                "478 bp barcode pass `window_first = 2` and leave `reference_length` ",
                "at 479; for the whole frame leave `reference_length` at 479."),
         call. = FALSE)
  }

  ## --- resolve the covered window ------------------------------------------
  ## built-in primer frames (1-based inclusive positions in the 479 bp frame);
  ## see the cyt b primer-frame reference for how these were established.
  builtin <- list(
    haem = c(frame_start = 2L, frame_end = 479L),
    leuc = c(frame_start = 2L, frame_end = 477L)
  )
  have_primer <- !is.null(primer)
  have_window <- !is.null(frame_start) || !is.null(frame_end)
  if (have_primer && have_window) {
    stop("Supply either `primer` or `frame_start`/`frame_end`, not both.",
         call. = FALSE)
  }
  if (have_primer) {
    if (!is.character(primer) || length(primer) != 1L || !(primer %in% names(builtin))) {
      stop("`primer` must be one of: ", paste(shQuote(names(builtin)), collapse = ", "),
           ". For any other primer set leave `primer = NULL` and pass ",
           "`frame_start`/`frame_end`.", call. = FALSE)
    }
    frame_start <- builtin[[primer]][["frame_start"]]
    frame_end   <- builtin[[primer]][["frame_end"]]
  } else {
    if (is.null(frame_start) || is.null(frame_end)) {
      stop("Supply `primer` (\"haem\"/\"leuc\") or both `frame_start` and ",
           "`frame_end` for a custom primer set.", call. = FALSE)
    }
    frame_start <- as.integer(frame_start)
    frame_end   <- as.integer(frame_end)
  }

  ## --- validate the window -------------------------------------------------
  if (is.na(frame_start) || is.na(frame_end) ||
      frame_start < 1L || frame_end > reference_length || frame_start > frame_end) {
    stop(sprintf(paste0("Invalid window: frame_start=%s, frame_end=%s must satisfy ",
                        "1 <= frame_start <= frame_end <= reference_length (%d)."),
                 frame_start, frame_end, reference_length), call. = FALSE)
  }
  ## The 478 bp barcode is frame columns 2-479, so a sequence padded to any other
  ## frame length and then cut would not line up with it column for column.
  ## (At window_first = 1 reference_length is left free, as it always was.)
  if (window_first > 1L && reference_length != .MALAVI_FRAME_WIDTH) {
    stop(sprintf(paste0("`reference_length` = %d cannot line up with the %s ",
                        "(frame columns %d-%d): it must be %d when window_first = %d."),
                 reference_length, .malavi_window_phrase(window_first), window_first,
                 .MALAVI_FRAME_WIDTH, .MALAVI_FRAME_WIDTH, window_first), call. = FALSE)
  }

  left_pad  <- frame_start - 1L
  right_pad <- reference_length - frame_end
  clean_len <- frame_end - frame_start + 1L

  ## --- frame the clean ASVs ------------------------------------------------
  ## All whitespace is removed, not just the ends: a sequence pasted out of a
  ## spreadsheet or a FASTA viewer can carry interior spaces or line breaks, and
  ## trimws() alone left those in, so a 478 bp ASV with one internal space was
  ## reported off-length and thrown away.
  s <- toupper(gsub("[[:space:]]+", "", seqs))

  ## `is_clean` must never be NA: nchar(NA) is NA, and an NA in a subscripted
  ## assignment is an error, so a single missing cell in an ASV table used to
  ## abort the whole call with "NAs are not allowed in subscripted assignments".
  ## A missing sequence is missing, not off-length, so it is reported separately
  ## and passed through as NA whatever `on_off_length` says.
  is_missing <- is.na(s)
  is_clean   <- !is_missing & nchar(s) == clean_len

  framed <- rep(NA_character_, length(s))
  framed[is_clean] <- paste0(strrep(pad_char, left_pad),
                             s[is_clean],
                             strrep(pad_char, right_pad))
  ## Line the framed sequences up with the barcode of the release: drop the frame
  ## columns before window_first (frame column 1 for the 478 bp barcode). At
  ## window_first = 1 nothing is dropped. Off-length sequences kept by
  ## on_off_length = "keep" are not framed and are not cut.
  if (window_first > 1L) {
    ## the frame column that becomes barcode position 1 (R/window.R)
    first_kept_column <- .malavi_frame_position(1L, window_first)
    ## A primer window that starts before the barcode puts template bases in the
    ## frame columns that are cut, and those bases are lost: say so.
    if (frame_start < first_kept_column && any(is_clean)) {
      warning(sprintf(paste0("frame_start = %d is before the %s, which starts at frame ",
                             "column %d: the first %d base(s) of each framed sequence ",
                             "are dropped."),
                      frame_start, .malavi_window_phrase(window_first), first_kept_column,
                      first_kept_column - frame_start), call. = FALSE)
    }
    framed[is_clean] <- substr(framed[is_clean], first_kept_column, reference_length)
  }

  if (any(is_missing)) {
    warning(sprintf("%d of %d sequence(s) are NA and were returned as NA.",
                    sum(is_missing), length(s)), call. = FALSE)
  }

  n_off <- sum(!is_clean & !is_missing)
  if (n_off > 0L) {
    ## Where the expected clean ASV lies. At window 1 the frame is the barcode and
    ## the wording is that of version 1.3.4, unchanged. At window 2 the primer
    ## window is still given in frame columns, so the message names them as frame
    ## columns and adds the barcode positions (1-478) they become, through the
    ## package's one display function, .malavi_position_label() (R/window.R).
    where <- if (window_first == 1L) {
      sprintf("frame positions %d-%d", frame_start, frame_end)
    } else {
      sprintf("frame columns %d-%d, %s", frame_start, frame_end,
              .malavi_barcode_span_words(frame_start, frame_end, window_first))
    }
    msg <- sprintf(paste0("%d of %d sequence(s) are not the expected clean ",
                          "length (%d bp, = %s) and were not ",
                          "framed. Off-length ASVs are likely indels, chimeras, ",
                          "or off-target product -- place them manually with ",
                          "blast_malavi()."),
                   n_off, length(s), clean_len, where)
    if (on_off_length == "error") stop(msg, call. = FALSE)
    warning(msg, call. = FALSE)
    if (on_off_length == "keep") framed[!is_clean & !is_missing] <-
      s[!is_clean & !is_missing]
    ## "set_na" (default): leave NA so the caller filters to screenable ASVs
  }

  names(framed) <- names(seqs)
  framed
}
