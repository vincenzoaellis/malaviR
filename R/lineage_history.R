#' Follow old lineage names forward through the Lineage History
#'
#' MalAvi lineage names are cited in hundreds of papers. Since 2026-09-25 every
#' change to what a name means -- a sequence completed under the old name, a
#' rename, a merge into another lineage, a removal -- is recorded in the
#' \code{"Lineage History"} table (see \code{\link{extract_table}}). This
#' function walks that table so an analysis made on an older release can be
#' mapped onto the current one.
#'
#' @param names Character vector of lineage names as used in the older analysis.
#' @param version MalAvi release to read, as \code{\link{extract_table}} takes it.
#' @return A \code{data.frame} with one row per input name: \code{name} (as
#'   given), \code{current} (the name in force in the release, \code{NA} when
#'   the lineage was removed, or the input name unchanged when the history has
#'   no event for it), \code{status} (one of \code{"unchanged"},
#'   \code{"renamed"}, \code{"merged"}, \code{"removed"},
#'   \code{"sequence_updated"}) and \code{trail} (the events walked, as one
#'   string, empty when unchanged). A name that is neither in the history nor in
#'   the release's Grand Lineage Summary is reported \code{status = "unknown"}.
#'   A change of a lineage's genus or species label (history events
#'   \code{genus_updated} and \code{species_updated}) does not change its name,
#'   so it does not change the result here; read those rows from the table.
#' @examples
#' lineage_history_map(c("SGS1", "STRALU01"))
#' @export
lineage_history_map <- function(names, version = "latest") {
  history <- extract_table("Lineage History", version = version)
  gls     <- extract_table("Grand Lineage Summary", version = version)
  known   <- unique(gls$LINEAGE_NAME)

  ## forward links: old name -> (event, new name), for the events that move a name
  moving  <- history[history$EVENT %in% c("renamed", "merged_into", "removed"), , drop = FALSE]
  updated <- unique(history$LINEAGE_NAME[history$EVENT == "sequence_updated"])

  one <- function(name) {
    ## follow the name through the rename/merge/removal rows (see
    ## .malavi_history_walk() below; malavi_issues() uses the same walk)
    walk  <- .malavi_history_walk(name, moving)
    trail <- walk$trail
    final_event <- walk$final_event
    if (walk$outcome == "removed") {
      return(list(current = NA_character_, status = "removed",
                  trail = paste(trail, collapse = "; ")))
    }
    ## the name the walk stopped at (on a cycle, the name it came back to)
    here <- walk$end
    status <- if (!is.na(final_event)) {
      if (final_event == "merged_into") "merged" else "renamed"
    } else if (here %in% updated) {
      "sequence_updated"
    } else if (here %in% known) {
      "unchanged"
    } else {
      "unknown"
    }
    list(current = if (status == "unknown") NA_character_ else here,
         status = status, trail = paste(trail, collapse = "; "))
  }

  rows <- lapply(as.character(names), one)
  out <- data.frame(
    name    = as.character(names),
    current = vapply(rows, function(r) r$current, character(1)),
    status  = vapply(rows, function(r) r$status, character(1)),
    trail   = vapply(rows, function(r) r$trail, character(1)),
    stringsAsFactors = FALSE)
  .malavi_attach_meta(out, malavi_version = .malavi_resolve_version(version))
}

## Walk one lineage name forward through the Lineage History rows that move a
## name (renamed, merged_into, removed). `moving` holds those rows, with columns
## EVENT, OLD_NAME and NEW_NAME; when a name has more than one such row the first
## is followed. `seen` lists names already visited, so a caller that starts the
## walk part-way along a chain (from a row's NEW_NAME) can put the row's OLD_NAME
## there and have a row that points back at itself detected.
##
## Returns a list:
##   end          the name the walk stopped at (NA after a removal);
##   outcome      "stopped" (a name with no further moving row), "removed" (the
##                chain ends in a removal row) or "cycle" (the walk came back to
##                a name already visited: a self-reference or a loop);
##   trail        the steps taken, one "OLD EVENT NEW" string each ("OLD removed"
##                for a removal);
##   final_event  the EVENT of the last row followed (NA if none).
## Used by lineage_history_map() and by the malavi_issues() check that history
## names resolve.
.malavi_history_walk <- function(start, moving, seen = character(0)) {
  here  <- start
  trail <- character(0)
  final_event <- NA_character_
  repeat {
    ## a name visited before: the chain loops (or points at itself)
    if (here %in% seen) {
      return(list(end = here, outcome = "cycle", trail = trail,
                  final_event = final_event))
    }
    ## no row moves this name any further: the walk ends here
    if (!here %in% moving$OLD_NAME) {
      return(list(end = here, outcome = "stopped", trail = trail,
                  final_event = final_event))
    }
    seen  <- c(seen, here)
    row   <- moving[match(here, moving$OLD_NAME), ]
    ## a removal row has no NEW_NAME
    trail <- c(trail, if (is.na(row$NEW_NAME)) paste(here, row$EVENT) else
      paste(here, row$EVENT, row$NEW_NAME))
    final_event <- row$EVENT
    ## a removal ends the chain: the name no longer leads to a lineage
    if (row$EVENT == "removed") {
      return(list(end = NA_character_, outcome = "removed", trail = trail,
                  final_event = final_event))
    }
    here <- row$NEW_NAME
  }
}
