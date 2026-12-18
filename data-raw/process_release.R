#!/usr/bin/env Rscript
## ---------------------------------------------------------------------------
## process_release.R — turn a MalAvi release zip into the bundled package data.
##
## Recurring maintainer workflow when a new MalAvi release arrives:
##   1. Drop the new MalAvi_<date>.zip into data-raw/
##   2. Run this script on a compute node:
##        Rscript data-raw/process_release.R                # newest zip in data-raw/
##        Rscript data-raw/process_release.R data-raw/MalAvi_2026-03-23.zip
##   3. Commit the new inst/extdata/*.rds (+ the archived zip) and push.
##
## A release zip contains one folder with 5 .xlsx tables + the .fas alignment
## (MalAvi_<date>.fas), all stamped with the release date (from 2026-09-25 also
## LineageHistory and GenomicResources; from the edition after 2026-09-15 also
## RemovedRecords and LineageNames, and a second .fas, CytbExtended_<date>.fas, with the
## longer reads that are not in GenBank). This script writes three files per release:
##   inst/extdata/malavi_db_<date>.rds    — list of the tables + alignment (DNAbin)
##   inst/extdata/malavi_blast_<date>.rds — list(db = ungapped DNAStringSet,
##                                               index = DECIPHER InvertedIndex)
##   inst/extdata/malavi_cytb_extended_<date>.rds — the longer reads (DNAbin list, empty
##                                                  when the release has none)
##
## Decision: ship the latest release only -> older malavi_db_*/malavi_blast_*/malavi_cytb_extended_*
## .rds files in inst/extdata are pruned (set KEEP below to keep more).
## The original .zip stays in data-raw/ for provenance.
## ---------------------------------------------------------------------------

## prepend the personal library for the *running* R version (harmless if absent)
rver <- paste(R.version$major, sub("\\..*", "", R.version$minor), sep = ".")
userlib <- file.path(Sys.getenv("HOME"), "R", "x86_64-pc-linux-gnu-library", rver)
if (dir.exists(userlib)) .libPaths(c(userlib, .libPaths()))

suppressPackageStartupMessages({
  library(readxl)
  library(ape)
})

KEEP <- 1L  # number of most-recent releases to keep bundled in inst/extdata

## --- locate repo root + paths -------------------------------------------------
## Run from the repo root (or anywhere; we resolve relative to this file if possible).
repo   <- normalizePath(".")
raw    <- file.path(repo, "data-raw")
outdir <- file.path(repo, "inst", "extdata")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## --- pick the release zip -----------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  zip_path <- normalizePath(args[1])
} else {
  zips <- list.files(raw, pattern = "^MalAvi_.*\\.zip$", full.names = TRUE)
  if (length(zips) == 0) stop("No MalAvi_*.zip found in data-raw/")
  zip_path <- zips[order(basename(zips), decreasing = TRUE)][1]  # newest by date in name
}
date_tag <- sub("^MalAvi_(.*)\\.zip$", "\\1", basename(zip_path))
## The tag becomes a folder name below, so it must be a real calendar date.
if (!grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", date_tag) || is.na(as.Date(date_tag, "%Y-%m-%d"))) {
  stop("The release zip name must be MalAvi_YYYY-MM-DD.zip; got ", basename(zip_path))
}
message("Release zip : ", basename(zip_path))
message("Date tag    : ", date_tag)

## --- extract to a temp dir ----------------------------------------------------
## (the unpacking is a package helper, R/release_files.R, so a test can run it)
release_files_env <- new.env()
for (f in c("R/extract_table.R", "R/release_files.R")) {
  sys.source(file.path(repo, f), envir = release_files_env)
}
files <- release_files_env$.malavi_unpack_release(zip_path, date_tag)

## helper: find the one file whose name starts with a given prefix (the rule is in
## R/release_files.R, so a test can run it)
pick <- function(prefix, ext) release_files_env$.malavi_pick_release_file(files, prefix, ext)

## --- read the 5 tables + alignment -------------------------------------------
message("Reading tables...")
tables <- list(
  grand_lineage_summary = readxl::read_excel(pick("GrandLineageSummary", "xlsx")),
  hosts_and_sites       = readxl::read_excel(pick("Hosts_and_Sites",     "xlsx")),
  morpho_species        = readxl::read_excel(pick("MorphoSpecies",       "xlsx")),
  references            = readxl::read_excel(pick("References",          "xlsx")),
  vector_data           = readxl::read_excel(pick("VectorData",          "xlsx"))
)
## The Lineage History table ships from the 2026-09-25 format on. A release ZIP
## without it (every one before that) gets the empty, correctly shaped table, so
## the bundle always has the element and extract_table() never has to guess.
## Found as the later tables are (R/release_files.R): exactly
## LineageHistory_<YYYY-MM-DD>.xlsx; two such files stop, and so does none in a
## release dated 2026-09-25 or later (.malavi_first_edition_by_prefix).
history_file <- release_files_env$.malavi_release_file_or_null(files, "LineageHistory",
                                                               date_tag)
if (!is.null(history_file)) {
  tables$lineage_history <- readxl::read_excel(history_file,
                                               col_types = "text")
} else {
  message("  (no LineageHistory table in this release; bundling it empty)")
  history_cols <- c("LINEAGE_NAME", "EVENT", "OLD_NAME", "NEW_NAME", "OLD_SEQUENCE",
                    "NEW_SEQUENCE", "DATE", "REASON", "SOURCE", "RELEASE",
                    "OLD_LABEL", "NEW_LABEL", "OLD_GENBANK_ACC", "SEQ")
  tables$lineage_history <- as.data.frame(
    setNames(replicate(length(history_cols), character(0), simplify = FALSE), history_cols),
    stringsAsFactors = FALSE)
}
## The Genomic Resources table, likewise (release format since 2026-09-25; none
## in a release dated 2026-09-25 or later stops).
genomic_file <- release_files_env$.malavi_release_file_or_null(files, "GenomicResources",
                                                               date_tag)
if (!is.null(genomic_file)) {
  tables$genomic_resources <- readxl::read_excel(genomic_file, col_types = "text")
} else {
  message("  (no GenomicResources table in this release; bundling it empty)")
  genomic_cols <- c("LINEAGE_NAME", "RESOURCE_TYPE", "ACCESSION", "DATABASE", "LENGTH_BP",
                    "DESCRIPTION", "HOST_SPECIES", "REFERENCE_NAME", "DOI", "NOTES")
  tables$genomic_resources <- as.data.frame(
    setNames(replicate(length(genomic_cols), character(0), simplify = FALSE), genomic_cols),
    stringsAsFactors = FALSE)
}
## Removed Records and the Table of Lineage Names (release format of the edition
## after 2026-09-15). Read by the package's own helpers (R/release_files.R), every
## cell as text, the header checked against the columns extract_table() knows.
## A release without the files (every one up to 2026-09-15) does not bundle them,
## so extract_table() returns them empty and marked absent; a release dated
## 2026-09-16 or later without them is refused.
tables <- release_files_env$.malavi_add_later_tables(tables, files, date_tag)

tables <- lapply(tables, as.data.frame)  # plain data.frames, not tibbles
for (nm in names(tables)) message(sprintf("  %-22s %d rows x %d cols",
                                          nm, nrow(tables[[nm]]), ncol(tables[[nm]])))

## --- detect + strip the "blank cell" export artifact -------------------------
## Some MalAvi release spreadsheets encode an empty cell as a shared-string cell
## with no value (<c t="s"><v/></c>). A reader that resolves the missing index
## lands on shared string 0, which is the very first header in the file (column
## A's name, e.g. "LINEAGE_NAME"). Blank cells therefore surface as the literal
## column-1 name scattered across many columns. The signature is mechanism-bound:
## the bogus value always equals names(df)[1]. We map those cells back to NA, and
## report what we changed so that a *new* kind of malformation in a future
## release is noticed here, before anything is shipped. The helpers are the
## package's own (R/release_files.R), so the rule is tested:
##   .malavi_scan_artifact(): count, per column, cells equal to the table's
##     first-column name (the artifact value).
##   .malavi_strip_artifact(df): set those cells to NA (character columns only).
scan_artifact <- release_files_env$.malavi_scan_artifact

message("Scanning tables for the blank-cell export artifact...")
for (nm in names(tables)) {
  before <- scan_artifact(tables[[nm]])
  n <- sum(before)
  if (n > 0) {
    message(sprintf("  %-22s %d artifact cell(s) -> NA  [cols: %s]",
                    nm, n, paste(names(before)[before > 0], collapse = ", ")))
    tables[[nm]] <- release_files_env$.malavi_strip_artifact(tables[[nm]])
  } else {
    message(sprintf("  %-22s clean", nm))
  }
}
## Pre-ship guard: refuse to bundle if any table still carries the artifact
## (i.e. a value identical to its own first-column name). This catches a future
## release whose malformation does not match the strip we just applied.
remaining <- vapply(tables, function(df) sum(scan_artifact(df)), integer(1))
if (any(remaining > 0)) {
  stop("Export artifact still present after stripping in: ",
       paste(names(remaining)[remaining > 0], collapse = ", "),
       ". Inspect the source .xlsx before shipping.", call. = FALSE)
}

message("Reading alignment...")
fas <- pick("MalAvi", "fas")
alignment <- ape::read.dna(fas, format = "fasta")
message(sprintf("  alignment              %d seqs x %d bp", nrow(alignment), ncol(alignment)))

## --- the barcode window (R/window.R) -----------------------------------------
## A release ships either the whole 479-column frame (every release up to
## 2026-09-15) or the 478 bp barcode, frame columns 2-479. The width of the
## release FASTA says which, and the bundle records it as
## metadata$window_first, which the package reads to place the reading frame.
## Any other width is refused: it would mean the FASTA is not a MalAvi
## barcode alignment, and guessing a frame for it would mistranslate every codon.
frame_width <- 479L
window_first <- switch(as.character(ncol(alignment)),
                       "479" = 1L,
                       "478" = 2L,
                       stop("The release alignment is ", ncol(alignment), " columns wide; ",
                            "a MalAvi release is 479 (the whole frame) or 478 (frame ",
                            "columns 2-479).", call. = FALSE))
message(sprintf("  window                 frame columns %d-%d (window_first = %d)",
                window_first, frame_width, window_first))

## --- sanity gate: does the alignment translate in that frame? ----------------
## Width alone cannot tell a 478-column FASTA cut at the right end (frame columns
## 2-479) from one cut at the wrong end (frame columns 1-478). The check
## translates every complete sequence in the chosen reading frame and in the two
## frames one and two bases from it, and refuses unless the chosen frame has
## fewer sequences with a stop codon than either shifted frame (the rule and the
## numbers it gives on release 2026-09-15 are written out above
## .malavi_release_frame_check() in R/window.R). The package's own function is
## sourced from R/, so the build applies exactly the tested check.
frame_check_env <- new.env()
for (f in c("R/internal.R", "R/window.R")) sys.source(file.path(repo, f), envir = frame_check_env)
frame_check <- frame_check_env$.malavi_release_frame_check(alignment, window_first)
message(sprintf(paste0("  reading frame check    %d complete sequences; with a stop codon: ",
                       "%d in the chosen frame, %d and %d in the shifted frames"),
                frame_check$n_complete, frame_check$with_stop[[1]],
                frame_check$with_stop[[2]], frame_check$with_stop[[3]]))

db_bundle <- c(tables, list(alignment = alignment, version = date_tag,
                            metadata = list(window_first = window_first)))

## --- the genus-outlier table for malavi_issues() -----------------------------
## Lineages whose nearest sequences are another genus (see the check "Parasite
## genus contradicts the nearest sequences" in R/malavi_issues.R). Computing it
## needs every pairwise distance in the alignment, about half a minute, so it
## is done once here and stored in the bundle; malavi_issues() reads it, and a
## test recomputes it from the bundled alignment to prove the two agree. The
## package's own functions are used, sourced from R/ so the table is derived by
## exactly the code that would compute it at call time.
message("Computing the genus-outlier table (all pairwise distances)...")
pkg_src <- new.env()
for (f in c("R/clean_names.R", "R/malavi_issues.R")) sys.source(file.path(repo, f), envir = pkg_src)
db_bundle$genus_outliers <- pkg_src$.malavi_genus_outliers_bundle(db_bundle)
message(sprintf("  genus outliers         %d lineages", nrow(db_bundle$genus_outliers)))

db_out <- file.path(outdir, sprintf("malavi_db_%s.rds", date_tag))
saveRDS(db_bundle, db_out, compress = "xz")
message("Wrote ", db_out, " (", round(file.size(db_out) / 1e3), " KB)")

## --- the longer cytochrome b reads ------------------------------------------
extended_reads <- release_files_env$.malavi_read_extended_reads(files, date_tag,
                                                                tables$genomic_resources)
extended_out <- file.path(outdir, sprintf("malavi_cytb_extended_%s.rds", date_tag))
saveRDS(extended_reads, extended_out, compress = "xz")
message("Wrote ", extended_out, " (", length(extended_reads), " longer reads)")

## --- build the DECIPHER BLAST index ------------------------------------------
## Mirrors MalAviBLAST/app.R: RemoveGaps() then IndexSeqs() on the ungapped db.
if (requireNamespace("DECIPHER", quietly = TRUE) &&
    requireNamespace("Biostrings", quietly = TRUE)) {
  message("Building DECIPHER BLAST index (this is the slow step)...")
  db_full <- Biostrings::readDNAStringSet(fas)
  db_ungapped <- DECIPHER::RemoveGaps(db_full)
  ## patternLength is the barcode's width: 479 or 478 (see the window above)
  index <- DECIPHER::IndexSeqs(db_ungapped, sensitivity = 0.99,
                               percentIdentity = 99, patternLength = ncol(alignment))
  blast_bundle <- list(db = db_ungapped, index = index, version = date_tag)
  blast_out <- file.path(outdir, sprintf("malavi_blast_%s.rds", date_tag))
  saveRDS(blast_bundle, blast_out, compress = "xz")
  message("Wrote ", blast_out, " (", round(file.size(blast_out) / 1e6, 1), " MB)")
} else {
  message("DECIPHER/Biostrings not available -- skipped BLAST index.")
  message("Install them and re-run, or build malavi_blast_", date_tag, ".rds separately.")
}

## --- prune to the KEEP most-recent releases ----------------------------------
prune <- function(pattern) {
  f <- list.files(outdir, pattern = pattern, full.names = TRUE)
  if (length(f) > KEEP) {
    drop <- f[order(basename(f), decreasing = TRUE)][-(seq_len(KEEP))]
    file.remove(drop)
    for (d in drop) message("Pruned old: ", basename(d))
  }
}
prune("^malavi_db_.*\\.rds$")
prune("^malavi_blast_.*\\.rds$")
prune("^malavi_cytb_extended_.*\\.rds$")

message("DONE process_release.R for ", date_tag)
