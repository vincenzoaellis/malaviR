#' Get the longer cytochrome b reads
#'
#' Returns the cytochrome \emph{b} reads of the release that are longer than the
#' barcode and are not in GenBank, as published with the release. They are not aligned
#' and not cut to the barcode window (see \code{\link{malavi_window}}); each contains
#' the barcode of its lineage.
#'
#' Each read is named by the accession and the lineage of its row in the Genomic
#' Resources table, for example \code{"TI-P36 AUTINF03"}. Longer reads that are in
#' GenBank have a row in that table (\code{RESOURCE_TYPE} \code{"cytb_extended"}) but
#' are not included here.
#'
#' @param version MalAvi release to read, as a date string (e.g.
#'   \code{"2026-12-18"}) or \code{"latest"} (default).
#' @return A \code{DNAbin} list with one read per element; empty for a release
#'   without such reads.
#' @seealso \code{\link{extract_table}}, \code{\link{extract_alignment}}
#' @examples
#' reads <- extract_cytb_extended()
#' length(reads)
#' head(names(reads))
#' range(lengths(reads))
#' @export
extract_cytb_extended <- function(version = "latest") {
  .malavi_load(version, "malavi_cytb_extended_")
}
