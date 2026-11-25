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
## A release zip contains one folder with 5 .xlsx tables + 1 .fas alignment, all
## stamped with the release date. This script writes two files per release:
##   inst/extdata/malavi_db_<date>.rds    — list of 5 tables + alignment (DNAbin)
##   inst/extdata/malavi_blast_<date>.rds — list(db = ungapped DNAStringSet,
##                                               index = DECIPHER InvertedIndex)
##
## Decision: ship the latest release only -> older malavi_db_*/malavi_blast_*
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
message("Release zip : ", basename(zip_path))
message("Date tag    : ", date_tag)

## --- extract to a temp dir ----------------------------------------------------
tmp <- file.path(tempdir(), paste0("malavi_", date_tag))
unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
utils::unzip(zip_path, exdir = tmp)
files <- list.files(tmp, recursive = TRUE, full.names = TRUE)

## helper: find the one file whose name starts with a given prefix
pick <- function(prefix, ext) {
  hit <- grep(sprintf("/%s.*\\.%s$", prefix, ext), files, value = TRUE, ignore.case = TRUE)
  if (length(hit) != 1) stop("Expected exactly one ", prefix, "*.", ext, " file; found ", length(hit))
  hit
}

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
history_file <- grep("/LineageHistory.*\\.xlsx$", files, value = TRUE, ignore.case = TRUE)
if (length(history_file) == 1) {
  tables$lineage_history <- readxl::read_excel(history_file,
                                               col_types = "text")
} else {
  message("  (no LineageHistory table in this release; bundling it empty)")
  history_cols <- c("LINEAGE_NAME", "EVENT", "OLD_NAME", "NEW_NAME", "OLD_SEQUENCE",
                    "NEW_SEQUENCE", "DATE", "REASON", "SOURCE", "RELEASE")
  tables$lineage_history <- as.data.frame(
    setNames(replicate(length(history_cols), character(0), simplify = FALSE), history_cols),
    stringsAsFactors = FALSE)
}
## The Genomic Resources table, likewise (release format since 2026-09-25).
genomic_file <- grep("/GenomicResources.*\\.xlsx$", files, value = TRUE, ignore.case = TRUE)
if (length(genomic_file) == 1) {
  tables$genomic_resources <- readxl::read_excel(genomic_file, col_types = "text")
} else {
  message("  (no GenomicResources table in this release; bundling it empty)")
  genomic_cols <- c("LINEAGE_NAME", "RESOURCE_TYPE", "ACCESSION", "DATABASE", "LENGTH_BP",
                    "DESCRIPTION", "HOST_SPECIES", "REFERENCE_NAME", "DOI", "SOURCE", "NOTES")
  tables$genomic_resources <- as.data.frame(
    setNames(replicate(length(genomic_cols), character(0), simplify = FALSE), genomic_cols),
    stringsAsFactors = FALSE)
}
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
## release is noticed here, before anything is shipped.
##
## scan_artifact(): count, per column, cells equal to the table's first-column
## name (the artifact value). Returns a named integer vector.
scan_artifact <- function(df) {
  col1 <- names(df)[1]
  vapply(df, function(col) sum(col == col1, na.rm = TRUE), integer(1))
}
## strip_artifact(): set those cells to NA (character columns only).
strip_artifact <- function(df) {
  col1 <- names(df)[1]
  for (j in seq_along(df)) {
    if (is.character(df[[j]])) {
      hit <- !is.na(df[[j]]) & df[[j]] == col1
      df[[j]][hit] <- NA
    }
  }
  df
}

message("Scanning tables for the blank-cell export artifact...")
for (nm in names(tables)) {
  before <- scan_artifact(tables[[nm]])
  n <- sum(before)
  if (n > 0) {
    message(sprintf("  %-22s %d artifact cell(s) -> NA  [cols: %s]",
                    nm, n, paste(names(before)[before > 0], collapse = ", ")))
    tables[[nm]] <- strip_artifact(tables[[nm]])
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

message("DONE process_release.R for ", date_tag)
