## Reading Removed Records and the Table of Lineage Names from a release ZIP
## (R/release_files.R, used by data-raw/process_release.R).
##
## The fixtures in fixtures/release_files/ are made-up tables (lineages TEST01 and
## TEST02). Some cells are stored as numbers, as a spreadsheet may hold them, to
## check that every cell is read back as text.

fixture_files <- function(folder) {
  list.files(test_path("fixtures", "release_files", folder), full.names = TRUE)
}

test_that("both later tables are read from a release, every cell as text", {
  skip_if_not_installed("readxl")
  tables <- malaviR:::.malavi_add_later_tables(list(), fixture_files("good"), "2026-12-01")
  expect_setequal(names(tables), c("removed_records", "lineage_names"))

  removed <- tables$removed_records
  expect_identical(names(removed), malaviR:::.malavi_removed_records_columns)
  expect_length(names(removed), 37L)
  expect_equal(nrow(removed), 2L)
  ## every column is character, the numeric cells included
  expect_true(all(vapply(removed, is.character, logical(1))))
  host <- removed[removed$RECORD_TYPE == "host_record", ]
  expect_identical(host$NUMBER_FOUND, "1")
  expect_identical(host$NUMBER_TESTED, "10")
  ## a blank cell is NA, as in every other table of the bundle
  expect_identical(host$LENGTH_BP, NA_character_)

  names_table <- tables$lineage_names
  expect_identical(names(names_table), c("LINEAGE_NAME", "ALT_NAME", "REFERENCE_NAME"))
  expect_true(all(vapply(names_table, is.character, logical(1))))
  expect_identical(names_table$ALT_NAME, c("1234", "hTEST2"))
})

test_that("a release before the first edition with the tables without the files bundles neither", {
  tables <- malaviR:::.malavi_add_later_tables(list(other = data.frame()),
                                               character(0), "2026-09-15")
  expect_identical(names(tables), "other")
})

test_that("a release from the first edition with the tables on without the files is refused", {
  expect_error(malaviR:::.malavi_add_later_tables(list(), character(0), "2026-09-16"),
               "has no RemovedRecords")
})

test_that("a file whose columns differ from the table's is refused", {
  skip_if_not_installed("readxl")
  expect_error(malaviR:::.malavi_read_release_table(fixture_files("bad_header"),
                                                    "LineageNames",
                                                    malaviR:::.malavi_lineage_names_columns),
               "expected LINEAGE_NAME, ALT_NAME, REFERENCE_NAME")
})

test_that("the file is found by its prefix, and two candidates are refused", {
  files <- c("/x/MalAvi_2026-12-01/LineageNames_2026-12-01.xlsx",
             "/x/MalAvi_2026-12-01/LineageHistory_2026-12-01.xlsx")
  expect_identical(malaviR:::.malavi_find_release_file(files, "LineageNames"), files[1])
  expect_null(malaviR:::.malavi_find_release_file(files, "RemovedRecords"))
  expect_error(malaviR:::.malavi_find_release_file(
    c(files, "/y/LineageNames_2026-12-02.xlsx"), "LineageNames"), "at most one")
})

test_that("only <Prefix>_<YYYY-MM-DD>.xlsx is the table's file", {
  files <- c("/x/MalAvi_2026-12-01/LineageNamesOld.xlsx",
             "/x/MalAvi_2026-12-01/LineageNames_draft.xlsx",
             "/x/MalAvi_2026-12-01/LineageNames_2026-12-01.xlsx.bak",
             "/x/MalAvi_2026-12-01/LineageNames_2026-12-01.xlsx")
  expect_identical(malaviR:::.malavi_find_release_file(files, "LineageNames"), files[4])
  ## a name that merely starts with the prefix is not the table
  expect_null(malaviR:::.malavi_find_release_file(files[1:3], "LineageNames"))
  ## so a release dated 2026-09-16 or later holding only such a file is refused
  expect_error(malaviR:::.malavi_release_file_or_null(files[1:3], "LineageNames",
                                                      "2026-12-01"),
               "has no LineageNames_<YYYY-MM-DD>.xlsx")
  ## two dated files are still two candidates
  expect_error(malaviR:::.malavi_find_release_file(
    c(files[4], "/y/LineageNames_2026-12-02.xlsx"), "LineageNames"), "at most one")
})

test_that("the release date tag must be an ISO date, and is compared as a date", {
  for (bad in c("latest", "2026-9-16", "2026-13-01", "2026-02-30", "", NA_character_)) {
    expect_error(malaviR:::.malavi_add_later_tables(list(), character(0), bad),
                 "must be an ISO date", info = bad)
  }
  expect_error(malaviR:::.malavi_release_date(c("2026-12-01", "2026-12-02")),
               "must be an ISO date")
  expect_identical(malaviR:::.malavi_release_date("2026-09-16"), as.Date("2026-09-16"))
  ## the boundary, as dates: the day before needs no file, the day itself does
  expect_length(suppressMessages(
    malaviR:::.malavi_add_later_tables(list(), character(0), "2026-09-15")), 0L)
  expect_error(malaviR:::.malavi_add_later_tables(list(), character(0), "2026-09-16"),
               "has no RemovedRecords")
  ## the Lineage History and Genomic Resources files follow the same rule, from
  ## their own first date, 2026-09-25
  expect_null(malaviR:::.malavi_release_file_or_null(character(0), "LineageHistory",
                                                     "2026-09-15"))
  expect_null(malaviR:::.malavi_release_file_or_null(character(0), "LineageHistory",
                                                     "2026-09-24"))
  expect_null(malaviR:::.malavi_release_file_or_null(character(0), "GenomicResources",
                                                     "2026-09-20"))
  expect_error(malaviR:::.malavi_release_file_or_null(character(0), "LineageHistory",
                                                      "2026-09-25"),
               "every release from 2026-09-25 on ships one")
  ## while Removed Records is required from 2026-09-16
  expect_error(malaviR:::.malavi_release_file_or_null(character(0), "RemovedRecords",
                                                      "2026-09-20"),
               "every release from 2026-09-16 on ships one")
  expect_error(malaviR:::.malavi_release_file_or_null(character(0), "GenomicResources",
                                                      "2026-12-01"),
               "has no GenomicResources")
  expect_error(malaviR:::.malavi_release_file_or_null(
    c("/x/LineageHistory_2026-12-01.xlsx", "/y/LineageHistory_2026-12-01.xlsx"),
    "LineageHistory", "2026-09-15"), "at most one")
})

test_that("an absent Removed Records has its 37 columns", {
  filled <- malaviR:::.malavi_fill_later_tables(list())
  expect_identical(names(filled$removed_records), malaviR:::.malavi_removed_records_columns)
  expect_length(names(filled$removed_records), 37L)
  expect_equal(nrow(filled$removed_records), 0L)
  expect_true(isTRUE(attr(filled$removed_records, "malavi_absent")))
  ## and so does the table extract_table() returns for a bundle that predates it
  ## (the bundled release, with the table taken out if it has one)
  bundle <- malaviR:::.malavi_load("latest")
  bundle$removed_records <- NULL
  with_mocked_bindings(
    .malavi_load = function(...) bundle,
    expect_identical(names(extract_table("Removed Records")),
                     malaviR:::.malavi_removed_records_columns))
})

test_that("the release alignment is found beside the second FASTA file of the release", {
  ## a made-up release folder: the folder itself is named MalAvi_<date>, so a match on
  ## the whole path would take both FASTA files for MalAvi*.fas. A file with MalAvi
  ## later in its name is not the alignment either.
  folder <- file.path(tempfile("release_"), "MalAvi_2026-12-01")
  dir.create(folder, recursive = TRUE)
  files <- file.path(folder, c("MalAvi_2026-12-01.fas", "CytbExtended_2026-12-01.fas",
                               "Other_MalAvi_x.fas", "References_2026-12-01.xlsx"))
  file.create(files)
  files <- list.files(dirname(folder), recursive = TRUE, full.names = TRUE)
  pick  <- malaviR:::.malavi_pick_release_file
  expect_identical(basename(pick(files, "MalAvi", "fas")), "MalAvi_2026-12-01.fas")
  expect_identical(basename(pick(files, "References", "xlsx")), "References_2026-12-01.xlsx")
  ## none and two are errors
  expect_error(pick(files, "VectorData", "xlsx"), "exactly one VectorData.*found 0")
  expect_error(pick(c(files, "/x/MalAvi_old.fas"), "MalAvi", "fas"), "found 2")
})


## ---- header checks for both tables, and the shapes a sheet can take ------------

## Write a one-sheet xlsx of text columns to `path` (writexl is used only here).
write_sheet <- function(path, columns, rows = 0L) {
  data <- as.data.frame(
    setNames(replicate(length(columns), rep("x", rows), simplify = FALSE), columns),
    stringsAsFactors = FALSE)
  writexl::write_xlsx(data, path)
  path
}

table_specs <- list(
  list(prefix = "RemovedRecords", columns = malaviR:::.malavi_removed_records_columns),
  list(prefix = "LineageNames",   columns = malaviR:::.malavi_lineage_names_columns))

test_that("a swapped, extra or missing column is refused for both tables", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("writexl")
  for (spec in table_specs) {
    columns <- spec$columns
    bad <- list(
      swapped = columns[c(2, 1, seq_along(columns)[-(1:2)])],
      extra   = c(columns, "EXTRA_COLUMN"),
      missing = columns[-length(columns)])
    for (kind in names(bad)) {
      folder <- tempfile("bad_"); dir.create(folder)
      path <- write_sheet(file.path(folder, paste0(spec$prefix, "_2026-12-01.xlsx")),
                          bad[[kind]], rows = 1L)
      expect_error(
        malaviR:::.malavi_read_release_table(path, spec$prefix, columns),
        "has the columns .*; expected", info = paste(spec$prefix, kind))
    }
  }
})

test_that("a sheet with no header row gets a clear message", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("writexl")
  folder <- tempfile("empty_"); dir.create(folder)
  path <- file.path(folder, "LineageNames_2026-12-01.xlsx")
  writexl::write_xlsx(data.frame(), path)
  expect_error(malaviR:::.malavi_read_release_table(path, "LineageNames",
                                                    malaviR:::.malavi_lineage_names_columns),
               "has no header row")
})

test_that("a table with the header and no rows is read as zero rows", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("writexl")
  for (spec in table_specs) {
    folder <- tempfile("zero_"); dir.create(folder)
    path <- write_sheet(file.path(folder, paste0(spec$prefix, "_2026-12-01.xlsx")),
                        spec$columns, rows = 0L)
    table <- malaviR:::.malavi_read_release_table(path, spec$prefix, spec$columns)
    expect_identical(names(table), spec$columns, info = spec$prefix)
    expect_equal(nrow(table), 0L, info = spec$prefix)
    ## every column of a zero-row table is character, as in a table with rows
    expect_true(all(vapply(table, is.character, logical(1))), info = spec$prefix)
  }
})

test_that("blank cells are NA in both tables, as in the others", {
  skip_if_not_installed("readxl")
  tables <- malaviR:::.malavi_add_later_tables(list(), fixture_files("good"), "2026-12-01")
  for (table in tables) expect_false(any(vapply(table, function(x) any(x == "", na.rm = TRUE),
                                                logical(1))))
  expect_true(anyNA(tables$removed_records))
})

## ---- workbooks written by the release build itself ------------------------------
##
## fixtures/release_files/python_writer and python_writer_empty are written by the
## MalAvi release build's own writer (openpyxl in write-only mode, a blank as an
## empty cell); a test on that side pins them to what the writer writes today.

test_that("tables written by the release build are read, blanks as NA", {
  skip_if_not_installed("readxl")
  tables <- malaviR:::.malavi_add_later_tables(list(), fixture_files("python_writer"),
                                               "2026-12-01")
  removed <- tables$removed_records
  expect_identical(names(removed), malaviR:::.malavi_removed_records_columns)
  expect_equal(nrow(removed), 2L)
  expect_true(all(vapply(removed, is.character, logical(1))))
  lineage_row <- removed[removed$RECORD_TYPE == "lineage", ]
  expect_identical(lineage_row$SEQUENCE, "ACGT")
  expect_identical(lineage_row$GENBANK_ACC, "XX000001")
  host <- removed[removed$RECORD_TYPE == "host_record", ]
  expect_identical(host$NUMBER_TESTED, "10")
  expect_identical(host$COMMENT, NA_character_)
  expect_identical(host$SEQUENCE, NA_character_)

  names_table <- tables$lineage_names
  expect_identical(names(names_table), malaviR:::.malavi_lineage_names_columns)
  expect_identical(names_table$ALT_NAME, c("1234", "hTEST2"))
  expect_identical(names_table$REFERENCE_NAME, c("Test 2020", NA_character_))
})

test_that("empty tables written by the release build are read as zero rows", {
  skip_if_not_installed("readxl")
  tables <- malaviR:::.malavi_add_later_tables(list(), fixture_files("python_writer_empty"),
                                               "2026-12-01")
  expect_identical(names(tables$removed_records), malaviR:::.malavi_removed_records_columns)
  expect_equal(nrow(tables$removed_records), 0L)
  expect_identical(names(tables$lineage_names), malaviR:::.malavi_lineage_names_columns)
  expect_equal(nrow(tables$lineage_names), 0L)
})

test_that("a file that is not a ZIP unpacks to nothing and is refused", {
  not_zip <- tempfile(fileext = ".zip")
  writeLines("not a zip", not_zip)
  expect_error(suppressWarnings(malaviR:::.malavi_unpack_release(not_zip, "2026-12-01")),
               "Nothing was unpacked")
})

## ---- the release ZIP path: unpack, find, add, fill ------------------------------

## Make MalAvi_<date>.zip holding a folder with the given tables (names in `with`)
## and one other file, as a release does. Returns the zip path.
make_release_zip <- function(date_tag, with = character(0)) {
  work <- tempfile("zipwork_"); dir.create(work)
  folder <- file.path(work, paste0("MalAvi_", date_tag)); dir.create(folder)
  writexl::write_xlsx(data.frame(LINEAGE_NAME = "TEST01"),
                      file.path(folder, paste0("GrandLineageSummary_", date_tag, ".xlsx")))
  for (spec in table_specs) {
    if (spec$prefix %in% with) {
      write_sheet(file.path(folder, paste0(spec$prefix, "_", date_tag, ".xlsx")),
                  spec$columns, rows = 1L)
    }
  }
  zip_path <- file.path(work, paste0("MalAvi_", date_tag, ".zip"))
  old <- setwd(work); on.exit(setwd(old))
  utils::zip(zip_path, paste0("MalAvi_", date_tag), flags = "-qr")
  zip_path
}

test_that("a release dated 2026-09-15 with no new tables unpacks, adds none and fills both", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("writexl")
  skip_if(Sys.which("zip") == "", "no zip program")
  zip_path <- make_release_zip("2026-09-15")
  files <- malaviR:::.malavi_unpack_release(zip_path, "2026-09-15")
  expect_true(any(grepl("GrandLineageSummary_2026-09-15", files)))
  tables <- suppressMessages(malaviR:::.malavi_add_later_tables(list(), files, "2026-09-15"))
  expect_length(tables, 0L)
  filled <- malaviR:::.malavi_fill_later_tables(tables)
  expect_true(isTRUE(attr(filled$removed_records, "malavi_absent")))
  expect_identical(names(filled$removed_records), malaviR:::.malavi_removed_records_columns)
  expect_identical(names(filled$lineage_names), malaviR:::.malavi_lineage_names_columns)
})

test_that("a release dated 2026-12-01 with both tables bundles both", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("writexl")
  skip_if(Sys.which("zip") == "", "no zip program")
  zip_path <- make_release_zip("2026-12-01", with = c("RemovedRecords", "LineageNames"))
  files <- malaviR:::.malavi_unpack_release(zip_path, "2026-12-01")
  tables <- malaviR:::.malavi_add_later_tables(list(), files, "2026-12-01")
  expect_setequal(names(tables), c("removed_records", "lineage_names"))
  filled <- malaviR:::.malavi_fill_later_tables(tables)
  expect_null(attr(filled$removed_records, "malavi_absent"))
  expect_equal(nrow(filled$removed_records), 1L)
})

test_that("a release dated 2026-12-01 missing one table is refused", {
  skip_if_not_installed("readxl")
  skip_if_not_installed("writexl")
  skip_if(Sys.which("zip") == "", "no zip program")
  zip_path <- make_release_zip("2026-12-01", with = "RemovedRecords")
  files <- malaviR:::.malavi_unpack_release(zip_path, "2026-12-01")
  expect_error(malaviR:::.malavi_add_later_tables(list(), files, "2026-12-01"),
               "has no LineageNames")
})

## ---- the blank-cell export artifact ----------------------------------------------

test_that("an artifact cell becomes NA in every table", {
  artifact <- data.frame(LINEAGE_NAME = c("TEST01", "TEST02"),
                         ALT_NAME = c("LINEAGE_NAME", "hTEST2"),
                         REFERENCE_NAME = c("Ref 2020", "LINEAGE_NAME"),
                         stringsAsFactors = FALSE)
  expect_identical(unname(malaviR:::.malavi_scan_artifact(artifact)), c(0L, 1L, 1L))
  stripped <- malaviR:::.malavi_strip_artifact(artifact)
  expect_identical(stripped$ALT_NAME, c(NA_character_, "hTEST2"))
  expect_identical(stripped$REFERENCE_NAME, c("Ref 2020", NA_character_))
  expect_identical(sum(malaviR:::.malavi_scan_artifact(stripped)), 0L)
})
