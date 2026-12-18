## Reading the release tables added after the 2026-09-15 format.
##
## Used by data-raw/process_release.R, which sources this file, to read
## Removed Records (RemovedRecords_<date>.xlsx) and the Table of Lineage Names
## (LineageNames_<date>.xlsx) from a release ZIP into the bundle. Kept in R/ so
## the reading rules are tested (tests/testthat/test-release_files.R) rather
## than living only in a script.
##
## Every cell is read as text (col_types = "text"). Read with guessed types,
## readxl turns NUMBER_FOUND, NUMBER_TESTED and LENGTH_BP into numbers ("12"
## becomes 12) and could read an all-digit cell of any column as a number; the
## bundle keeps the values exactly as the release wrote them, as it does for the
## Lineage History and Genomic Resources tables. A blank cell is NA, as in every
## other table of the bundle: the release writes a blank as a truly empty cell,
## which readxl reads as NA.

## The first release that ships Removed Records and the Table of Lineage Names,
## 2026-09-16 (the edition after 2026-09-15). This date is a convention, not a
## record of a shipped file: no release before the build that writes these tables
## contains them, and the Python side dates its own first edition separately.
## process_release.R refuses a ZIP of
## this date or later that lacks either file, because a bundle without them would
## make extract_table() report the tables absent for a release that has them.
.malavi_first_edition_with_tables <- "2026-09-16"

## The first release date from which each of the four later files is required,
## by file prefix. The Lineage History and Genomic Resources files have shipped
## in every release ZIP built since 2026-09-25, when the release format gained
## them; Removed Records and the Table of Lineage Names from
## .malavi_first_edition_with_tables.
.malavi_first_edition_by_prefix <- c(
  LineageHistory   = "2026-09-25",
  GenomicResources = "2026-09-25",
  RemovedRecords   = .malavi_first_edition_with_tables,
  LineageNames     = .malavi_first_edition_with_tables
)

## The release file name prefix and the columns of each table, keyed by the
## bundle element. The column lists are the ones extract_table() uses for the
## empty form of each table (R/extract_table.R).
.malavi_later_table_files <- function() {
  list(
    removed_records = list(prefix = "RemovedRecords",
                           columns = .malavi_removed_records_columns),
    lineage_names   = list(prefix = "LineageNames",
                           columns = .malavi_lineage_names_columns)
  )
}

## The one file in `files` (paths from the unpacked ZIP) named exactly
## `<prefix>_<YYYY-MM-DD>.xlsx`, or NULL when there is none. The name is
## anchored to that form, so a file whose name merely starts with the prefix
## (e.g. "LineageNamesOld.xlsx", or a "LineageNames_draft.xlsx" left beside the
## table) is never read as the table. More than one match is an error: the
## table could not be told apart from another.
.malavi_find_release_file <- function(files, prefix) {
  hit <- grep(sprintf("(^|/)%s_[0-9]{4}-[0-9]{2}-[0-9]{2}\\.xlsx$", prefix), files,
              value = TRUE, ignore.case = TRUE)
  if (length(hit) > 1L) {
    stop("Expected at most one ", prefix, "_<YYYY-MM-DD>.xlsx file; found ", length(hit),
         ": ", paste(basename(hit), collapse = ", "), call. = FALSE)
  }
  if (length(hit) == 0L) return(NULL)
  hit
}

## The one file in `files` (paths from the unpacked ZIP) whose own name starts with
## `prefix` and has the extension `ext`; none or several is an error. Only the file
## name is compared, not the folder: the folder in a release ZIP is itself named
## MalAvi_<date>, and from the 478 bp edition on it holds two FASTA files
## (MalAvi_<date>.fas and CytbExtended_<date>.fas).
.malavi_pick_release_file <- function(files, prefix, ext) {
  hit <- files[grepl(sprintf("^%s.*\\.%s$", prefix, ext), basename(files),
                     ignore.case = TRUE)]
  if (length(hit) != 1L) {
    stop("Expected exactly one ", prefix, "*.", ext, " file; found ", length(hit),
         call. = FALSE)
  }
  hit
}

## `date_tag` as a Date, or an error saying it is not an ISO date (YYYY-MM-DD).
## The release date decides whether the later tables are required, so a tag
## that is not a date must stop the bundle rather than be compared as text.
.malavi_release_date <- function(date_tag) {
  tag <- as.character(date_tag)
  parsed <- if (length(tag) == 1L && !is.na(tag) &&
                grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", tag)) {
    as.Date(tag, format = "%Y-%m-%d", optional = TRUE)
  } else {
    as.Date(NA)
  }
  if (is.na(parsed)) {
    stop("The release date tag must be an ISO date, YYYY-MM-DD; got ",
         if (length(tag) == 1L) sQuote(tag, FALSE) else paste(length(tag), "values"),
         ". Name the release ZIP MalAvi_<YYYY-MM-DD>.zip.", call. = FALSE)
  }
  parsed
}

## Read one later table from the release, every cell as text, or NULL when the
## release has no file for it. The header must be exactly `columns`, in order;
## any other header stops, so a changed format is noticed before it is bundled.
.malavi_read_release_table <- function(files, prefix, columns) {
  path <- .malavi_find_release_file(files, prefix)
  if (is.null(path)) return(NULL)
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Reading ", basename(path), " needs the readxl package.", call. = FALSE)
  }
  table <- as.data.frame(readxl::read_excel(path, col_types = "text"),
                         stringsAsFactors = FALSE)
  if (ncol(table) == 0L) {
    stop(basename(path), " has no header row; expected the columns ",
         paste(columns, collapse = ", "), ".", call. = FALSE)
  }
  if (!identical(names(table), columns)) {
    stop(basename(path), " has the columns ", paste(names(table), collapse = ", "),
         "; expected ", paste(columns, collapse = ", "), ".", call. = FALSE)
  }
  ## A blank cell stays NA, as in the other tables of the bundle (the release
  ## writes a blank as an empty cell, never as an empty string).
  table
}

## Unpack a release ZIP into a fresh folder under tempdir() and list the files in
## it (full paths). Used by data-raw/process_release.R.
.malavi_unpack_release <- function(zip_path, date_tag) {
  folder <- file.path(tempdir(), paste0("malavi_", date_tag))
  unlink(folder, recursive = TRUE)
  dir.create(folder, recursive = TRUE)
  unpacked <- utils::unzip(zip_path, exdir = folder)
  files <- list.files(folder, recursive = TRUE, full.names = TRUE)
  ## utils::unzip() warns and returns nothing for a file that is not a ZIP; stop
  ## here rather than later with a misleading "has no ..." message.
  if (length(unpacked) == 0L || length(files) == 0L) {
    stop("Nothing was unpacked from ", basename(zip_path),
         "; it is not a release ZIP, or it is empty.", call. = FALSE)
  }
  files
}

## The path of the one `<prefix>_<YYYY-MM-DD>.xlsx` in `files`, or NULL when the
## release has none and is dated before the table's own first date
## (.malavi_first_edition_by_prefix). From that date on a missing file is an
## error, and two matching files are an error at any date
## (.malavi_find_release_file()). Used for the four tables added after the five
## original ones: Lineage History, Genomic Resources, Removed Records and the
## Table of Lineage Names, so all four are found the same way.
.malavi_release_file_or_null <- function(files, prefix, date_tag) {
  release_date <- .malavi_release_date(date_tag)
  first <- .malavi_first_edition_by_prefix[[prefix]]
  path <- .malavi_find_release_file(files, prefix)
  if (is.null(path) && release_date >= as.Date(first)) {
    stop("Release ", date_tag, " has no ", prefix, "_<YYYY-MM-DD>.xlsx file; every ",
         "release from ", first, " on ships one.", call. = FALSE)
  }
  path
}

## Read Removed Records and the Table of Lineage Names of a release into
## `tables` (a named list). A table the release has no file for is left out, so
## extract_table() returns its empty form marked absent. For a release dated
## .malavi_first_edition_with_tables or later a missing file is an error instead.
.malavi_add_later_tables <- function(tables, files, date_tag) {
  for (key in names(.malavi_later_table_files())) {
    spec <- .malavi_later_table_files()[[key]]
    ## Refuses a non-date tag, two matching files, or a missing file from the
    ## first edition with the tables on (compared as dates).
    path <- .malavi_release_file_or_null(files, spec$prefix, date_tag)
    if (is.null(path)) {
      message("  (no ", spec$prefix, " table in this release; not bundled)")
      next
    }
    ## The one path found above, so the file is looked up once.
    tables[[key]] <- .malavi_read_release_table(path, spec$prefix, spec$columns)
  }
  tables
}

## The longer cytochrome b reads of a release (CytbExtended_<date>.fas) as a DNAbin list,
## each named "ACCESSION LINEAGE_NAME"; an empty list when the release has none. The
## reads must be exactly those of the Genomic Resources rows of type cytb_extended that
## are not in GenBank, so a release whose file is missing or incomplete is refused
## instead of being bundled without its reads.
.malavi_read_extended_reads <- function(files, date_tag, genomic_resources) {
  path <- files[basename(files) == paste0("CytbExtended_", date_tag, ".fas")]
  reads <- if (length(path) == 0L) structure(list(), class = "DNAbin") else ape::read.FASTA(path)
  listed <- genomic_resources[genomic_resources$RESOURCE_TYPE %in% "cytb_extended" &
                                !genomic_resources$DATABASE %in% "GenBank", ]
  expected <- paste(listed$ACCESSION, listed$LINEAGE_NAME)
  if (!identical(sort(as.character(names(reads))), sort(expected))) {
    stop("CytbExtended_", date_tag, ".fas does not hold exactly the longer reads listed in ",
         "Genomic Resources; they differ in: ",
         paste(c(setdiff(expected, names(reads)), setdiff(names(reads), expected)),
               collapse = ", "), call. = FALSE)
  }
  reads
}

## ---- the blank-cell export artifact ---------------------------------------------
##
## Some MalAvi release spreadsheets encode an empty cell as a shared-string cell
## with no value (<c t="s"><v/></c>). A reader that resolves the missing index
## lands on shared string 0, the first header in the file (column A's name, e.g.
## "LINEAGE_NAME"), so blank cells surface as the literal column-1 name.
## data-raw/process_release.R finds those cells with .malavi_scan_artifact() and
## puts the blank back with .malavi_strip_artifact(). Kept here, not in the
## script, so the rule is tested.

## Count, per column, the cells equal to the table's first-column name (the
## artifact value). Returns a named integer vector.
.malavi_scan_artifact <- function(df) {
  col1 <- names(df)[1]
  vapply(df, function(col) sum(col == col1, na.rm = TRUE), integer(1))
}

## Set the artifact cells of the character columns of `df` to NA, the blank of
## every table in the bundle.
.malavi_strip_artifact <- function(df) {
  col1 <- names(df)[1]
  for (j in seq_along(df)) {
    if (is.character(df[[j]])) {
      hit <- !is.na(df[[j]]) & df[[j]] == col1
      df[[j]][hit] <- NA_character_
    }
  }
  df
}
