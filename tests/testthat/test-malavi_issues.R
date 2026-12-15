## The property the whole design exists for: every sentence malavi_issues() prints is
## written from what its check found in the loaded release, so an issue a release fixes
## drops out by itself. These tests therefore derive their expectations from the same
## release rather than remembering what the 2026-03-23 release showed -- the earlier
## version of this file did remember (SETCAE02, PLOCUC14-16, seven N/A-genus lineages)
## and every one of those went stale the day release 2026-09-15 fixed them.

test_that("malavi_issues prints a heading naming the release, and nothing else", {
  out <- capture.output(malavi_issues())
  expect_equal(out[1],
               paste0("Known issues in the current MalAvi data release; ",
                      "MalAvi version ", malavi_version()))
  expect_equal(out[2], "")
})

test_that("the result is one row per issue the release actually shows", {
  capture.output(res <- malavi_issues())
  expect_s3_class(res, "data.frame")
  expect_named(res, c("title", "text"))

  registry <- malaviR:::.malavi_issue_registry()
  ctx      <- malaviR:::.malavi_issue_context("latest")
  found    <- vapply(registry,
                     function(i) length(unique(as.character(i$check(ctx)))) > 0,
                     logical(1))
  titles   <- vapply(registry, function(i) i$title, character(1))

  ## exactly the issues whose check found something, in registry order
  expect_equal(res$title, titles[found])
  expect_equal(nrow(res), sum(found))
})

test_that("the text is derived from the release, not stored", {
  registry <- malaviR:::.malavi_issue_registry()
  ctx      <- malaviR:::.malavi_issue_context("latest")
  capture.output(res <- malavi_issues())

  for (issue in registry) {
    affected <- unique(as.character(issue$check(ctx)))
    if (length(affected) == 0) {
      ## an issue the release no longer shows contributes no text at all
      expect_false(issue$title %in% res$title)
      next
    }
    txt <- res$text[res$title == issue$title]
    expect_length(txt, 1)
    ## the sentence names what the check found; the first affected lineage is the
    ## cheapest thing to assert without re-implementing the describe() prose
    first <- clean_names(affected[1])
    expect_true(grepl(first, txt, fixed = TRUE),
                info = paste(issue$title, "should name", first))
  }
})

## The morphospecies issue, checked against the Grand Lineage Summary that
## malavi_issues() reads: one text naming every lineage listed more than once and its
## species, and no text when there is none. Returns the text.
expect_morphospecies_text <- function() {
  gls <- extract_table("Grand Lineage Summary")
  dup <- sort(unique(gls$LINEAGE_NAME[duplicated(gls$LINEAGE_NAME)]))
  capture.output(res <- malavi_issues())
  txt <- res$text[res$title == "One lineage listed as more than one morphospecies"]
  expect_length(txt, if (length(dup) == 0) 0 else 1)
  for (lin in dup) {
    sp <- unique(gls$SPECIES_NAME[gls$LINEAGE_NAME == lin])
    sp <- sp[!is.na(sp) & nzchar(sp)]
    expect_match(txt, paste0("Lineage ", lin, " is listed as "))
    for (s in sp) {
      ## the second and later species are abbreviated to the genus initial
      expect_true(grepl(s, txt, fixed = TRUE) ||
                    grepl(sub("^(\\w)\\w+ ", "\\1. ", s), txt, fixed = TRUE),
                  info = paste(lin, "should name", s))
    }
  }
  txt
}

test_that("the morphospecies issue reads its species from the table", {
  expect_morphospecies_text()
})

test_that("TUPHI01 of release 2026-09-15 is reported as two morphospecies", {
  ## A later release lists TUPHI01 once. The fixture is the Grand Lineage Summary of
  ## release 2026-09-15, cut to TUPHI01 (two rows) and the lineages before and after it.
  frozen <- utils::read.csv(test_path("fixtures", "gls_TUPHI01_2026-09-15.csv"),
                            colClasses = "character", na.strings = "")
  bundle <- malaviR:::.malavi_load("latest")
  bundle$grand_lineage_summary <- frozen
  with_mocked_bindings(
    .malavi_load = function(...) bundle,
    txt <- expect_morphospecies_text())
  expect_match(txt, "Lineage TUPHI01 is listed as two morphospecies")
  expect_match(txt, "Haemoproteus minutus", fixed = TRUE)
  expect_match(txt, "H. asymmetricus", fixed = TRUE)
  ## the two lineages listed once are not in it
  for (once in setdiff(frozen$LINEAGE_NAME, "TUPHI01")) {
    expect_false(grepl(once, txt, fixed = TRUE))
  }
})

test_that("the counts in the prose match the data, not a remembered number", {
  gls      <- extract_table("Grand Lineage Summary")
  n_no_gen <- length(unique(gls$LINEAGE_NAME[!is.na(gls$GENUS_NAME) &
                                               gls$GENUS_NAME == "N/A"]))
  capture.output(res <- malavi_issues())
  txt <- res$text[res$title == "No parasite genus listed"]
  if (n_no_gen == 0) {
    expect_length(txt, 0)
  } else {
    expect_match(txt, paste0("^", n_no_gen, " lineage"))
  }
})

test_that("the report carries no registry bookkeeping", {
  txt <- paste(capture.output(malavi_issues()), collapse = "\n")

  ## a list to read, not a table to program against
  expect_false(grepl("PRESENT", txt))
  expect_false(grepl("not_checked", txt))
  expect_false(grepl("reported by", txt))
  expect_false(grepl("recorded in", txt))
  expect_false(grepl("n_affected", txt))
  expect_false(grepl("Suggested workaround", txt))
  expect_false(grepl("extract_table\\(", txt))
})

test_that("the retired issues stay retired", {
  ## Sequence-name shape and cross-genus ambiguous pairs were dropped on
  ## 2026-08-05: the first is a well-known convention rather than a fault, and
  ## the second reported weak evidence alongside strong.
  txt <- paste(capture.output(malavi_issues()), collapse = "\n")
  expect_false(grepl("two shapes", txt))
  expect_false(grepl("ambiguous", txt))
})

test_that("every registry entry has a check, a describe and a title", {
  registry <- malaviR:::.malavi_issue_registry()
  expect_true(all(vapply(registry, function(i) is.function(i$check), logical(1))))
  expect_true(all(vapply(registry, function(i) is.function(i$describe), logical(1))))
  expect_true(all(vapply(registry, function(i) nzchar(i$title), logical(1))))
})

## ---- the genus-versus-neighbors check ----------------------------------------

## a hand-made alignment: `base` and three one-substitution relatives form a
## cluster; `far` and one relative differ from the cluster at every fourth
## position (about 25 % divergence, the order of a genus difference)
.genus_fixture <- function(seed = 1) {
  set.seed(seed)
  base <- sample(c("A", "C", "G", "T"), 479, replace = TRUE)
  mutate <- function(x, at) { x[at] <- ifelse(x[at] == "A", "C", "A"); x }
  far <- base
  far[seq(1, 479, by = 4)] <- ifelse(far[seq(1, 479, by = 4)] == "G", "T", "G")
  list(base = base, far = far, mutate = mutate)
}

test_that("the genus check finds a lineage planted inside a cluster of another genus", {
  f <- .genus_fixture()
  charmat <- rbind(P1 = f$base, P2 = f$mutate(f$base, 10), P3 = f$mutate(f$base, 20),
                   WRONG = f$mutate(f$base, 30), H1 = f$far, H2 = f$mutate(f$far, 40))
  genus <- c("Plasmodium", "Plasmodium", "Plasmodium", "Haemoproteus",
             "Haemoproteus", "Haemoproteus")
  out <- malaviR:::.malavi_genus_outliers(charmat, genus)
  expect_equal(out$lineage, "WRONG")
  expect_equal(out$genus, "Haemoproteus")
  expect_equal(out$neighbor_genus, "Plasmodium")
  expect_equal(out$n_neighbors, 3L)
  expect_equal(out$n_neighbors_other, 3L)
  expect_equal(out$nearest_mismatches, 1L)
  expect_equal(out$nearest_comparable, 479L)
  ## the two real Haemoproteus have only one neighbor each: below the minimum
  expect_false(any(c("H1", "H2") %in% out$lineage))
})

test_that("the genus check needs enough neighbors, enough overlap and a known genus", {
  f <- .genus_fixture(2)
  ## two neighbors only: not reported
  charmat <- rbind(P1 = f$base, P2 = f$mutate(f$base, 10), WRONG = f$mutate(f$base, 30))
  out <- malaviR:::.malavi_genus_outliers(charmat, c("Plasmodium", "Plasmodium", "Haemoproteus"))
  expect_equal(nrow(out), 0L)
  ## three neighbors, but the lineage is mostly undetermined: not reported
  short <- f$mutate(f$base, 30); short[1:200] <- "N"
  charmat <- rbind(P1 = f$base, P2 = f$mutate(f$base, 10), P3 = f$mutate(f$base, 20), WRONG = short)
  out <- malaviR:::.malavi_genus_outliers(charmat, c(rep("Plasmodium", 3), "Haemoproteus"))
  expect_equal(nrow(out), 0L)
  ## an undetermined stretch that still leaves enough overlap is counted right
  short <- f$mutate(f$base, 30); short[1:100] <- "-"
  charmat <- rbind(P1 = f$base, P2 = f$mutate(f$base, 10), P3 = f$mutate(f$base, 20), WRONG = short)
  out <- malaviR:::.malavi_genus_outliers(charmat, c(rep("Plasmodium", 3), "Haemoproteus"))
  expect_equal(out$lineage, "WRONG")
  expect_equal(out$nearest_comparable, 379L)
  ## an unknown genus neither reports nor counts as a neighbor
  charmat <- rbind(P1 = f$base, P2 = f$mutate(f$base, 10), P3 = f$mutate(f$base, 20), WRONG = f$mutate(f$base, 30))
  out <- malaviR:::.malavi_genus_outliers(charmat, c(rep("Plasmodium", 3), NA))
  expect_equal(nrow(out), 0L)
  out <- malaviR:::.malavi_genus_outliers(charmat, c("Plasmodium", "Plasmodium", NA, "Haemoproteus"))
  expect_equal(nrow(out), 0L)
})

test_that("on the release, every reported genus outlier really sits among another genus", {
  ctx <- malaviR:::.malavi_issue_context("latest")
  out <- malaviR:::.malavi_genus_outliers_ctx(ctx)
  skip_if(nrow(out) == 0, "no lineage contradicts its nearest sequences in this release")
  expect_true(all(out$genus != out$neighbor_genus))
  expect_true(all(out$n_neighbors >= malaviR:::.MALAVI_GENUS_MIN_NEIGHBORS))
  expect_true(all(out$n_neighbors_other >= malaviR:::.MALAVI_GENUS_MIN_SHARE * out$n_neighbors))
  expect_true(all(out$nearest_mismatches <= malaviR:::.MALAVI_GENUS_MAX_MISMATCH))
  expect_true(all(out$nearest_comparable >= malaviR:::.MALAVI_GENUS_MIN_COMPARABLE))
  ## the sentence states the count, the rule once, and every lineage by name;
  ## the per-lineage detail stays in the table, not the sentence
  registry <- malaviR:::.malavi_issue_registry()
  issue <- registry[[which(vapply(registry, function(i) i$title, character(1)) ==
                             "Parasite genus contradicts the nearest sequences")]]
  txt <- issue$describe(issue$check(ctx), ctx)
  expect_true(startsWith(txt, paste0(nrow(out), " lineage")))
  expect_true(grepl("within five mismatches", txt, fixed = TRUE))
  expect_true(grepl(paste0("Lineages are: ", paste(sort(out$lineage), collapse = ", "), "."),
                    txt, fixed = TRUE))
  expect_false(grepl("the nearest is", txt, fixed = TRUE))
  ## the second call reads the cache rather than recomputing
  expect_identical(malaviR:::.malavi_genus_outliers_ctx(ctx), out)
})

test_that("the genus-outlier table stored in the bundle is what a fresh computation gives", {
  ## the release build stores the table so malavi_issues() stays quick; this
  ## recomputes it from the bundled alignment (about half a minute) so a stale
  ## table cannot survive a rebuild of the alignment without one
  skip_if(identical(Sys.getenv("MALAVI_SKIP_SLOW"), "true"), "slow test skipped")
  bundle <- malaviR:::.malavi_load("latest")
  skip_if(is.null(bundle$genus_outliers), "this bundle carries no stored genus-outlier table")
  fresh <- malaviR:::.malavi_genus_outliers_bundle(bundle)
  expect_equal(bundle$genus_outliers, fresh)
})


test_that("the lineage-history check reports rows whose names do not resolve", {
  registry <- malaviR:::.malavi_issue_registry()
  issue <- registry[[which(vapply(registry, function(i) i$title, character(1)) ==
                           "Lineage history names that do not resolve")]]
  gls <- data.frame(LINEAGE_NAME = c("KEEP01", "TARGET01", "STILLHERE01"),
                    stringsAsFactors = FALSE)
  history <- data.frame(
    EVENT    = c("renamed", "merged_into", "removed", "sequence_updated", "removed"),
    OLD_NAME = c("OLD01", "STILLHERE01", "GONE01", "KEEP01", "STILLHERE01"),
    NEW_NAME = c("TARGET01", "TARGET01", "", "KEEP01", ""),
    stringsAsFactors = FALSE)
  affected <- issue$check(list(gls = gls, history = history))
  ## the good rows: OLD01 -> TARGET01 (old gone, new present), GONE01 removed, KEEP01 updated
  ## the bad rows: STILLHERE01 merged yet still present; STILLHERE01 removed yet still present
  expect_setequal(affected, c("STILLHERE01 (merged_into)", "STILLHERE01 (removed)"))
  expect_match(issue$describe(affected, list()), "2 rows")
  ## an empty history is no issue
  expect_length(issue$check(list(gls = gls, history = history[0, ])), 0)
})

test_that("the lineage-history check follows later events and checks label events", {
  ## The 478 bp edition adds genus_updated and species_updated rows (same name,
  ## new label), and a name updated in one edition can be merged or removed in a
  ## later one. Neither may be reported as unresolved when the history is
  ## consistent, and a label row for a lineage that is gone must be.
  registry <- malaviR:::.malavi_issue_registry()
  issue <- registry[[which(vapply(registry, function(i) i$title, character(1)) ==
                           "Lineage history names that do not resolve")]]
  gls <- data.frame(LINEAGE_NAME = c("KEEP01", "SURV01"), stringsAsFactors = FALSE)
  history <- data.frame(
    LINEAGE_NAME = c("OLD01", "SURV01", "SHORT01", "SHORT01", "KEEP01", "LOST01"),
    EVENT    = c("sequence_updated", "merged_into", "sequence_updated", "removed",
                 "genus_updated", "species_updated"),
    OLD_NAME = c("OLD01", "OLD01", "SHORT01", "SHORT01", "KEEP01", "LOST01"),
    NEW_NAME = c("OLD01", "SURV01", "SHORT01", "", "KEEP01", "LOST01"),
    stringsAsFactors = FALSE)
  affected <- issue$check(list(gls = gls, history = history))
  ## OLD01 was completed, then merged into SURV01; SHORT01 was completed, then
  ## removed; KEEP01 changed genus and is present. Only LOST01, relabeled but not
  ## in the release, is reported.
  expect_identical(affected, "LOST01 (species_updated)")
})

test_that("the lineage-history check walks each chain and refuses loops", {
  registry <- malaviR:::.malavi_issue_registry()
  issue <- registry[[which(vapply(registry, function(i) i$title, character(1)) ==
                           "Lineage history names that do not resolve")]]
  gls <- data.frame(LINEAGE_NAME = c("KEEP01", "FINAL01"), stringsAsFactors = FALSE)
  check_rows <- function(event, old_name, new_name) {
    issue$check(list(gls = gls, history = data.frame(
      EVENT = event, OLD_NAME = old_name, NEW_NAME = new_name,
      stringsAsFactors = FALSE)))
  }
  ## a name renamed to itself, not in the release: it leads nowhere
  expect_identical(check_rows("renamed", "SELF01", "SELF01"), "SELF01 (renamed)")
  ## two names renamed into each other: neither leads to the release
  expect_setequal(check_rows(c("renamed", "renamed"), c("LOOPA01", "LOOPB01"),
                             c("LOOPB01", "LOOPA01")),
                  c("LOOPA01 (renamed)", "LOOPB01 (renamed)"))
  ## a three-name loop that one row leads into is refused for that row too
  expect_setequal(check_rows(c("renamed", "renamed", "merged_into", "renamed"),
                             c("INTO01", "LA01", "LB01", "LC01"),
                             c("LA01", "LB01", "LC01", "LA01")),
                  c("INTO01 (renamed)", "LA01 (renamed)", "LB01 (merged_into)",
                    "LC01 (renamed)"))
  ## a history in which every row resolves reports nothing (not one empty row)
  expect_identical(check_rows("renamed", "OLDNAME01", "KEEP01"), character(0))
  ## a chain that ends in the release is fine, however long
  expect_length(check_rows(c("renamed", "renamed", "merged_into"),
                           c("A01", "B01", "C01"), c("B01", "C01", "FINAL01")), 0)
  ## completed, then merged: the completion row still resolves through the merge
  expect_length(check_rows(c("sequence_updated", "merged_into"),
                           c("DONE01", "DONE01"), c("DONE01", "FINAL01")), 0)
  ## completed, then removed: the completion row resolves to the removal
  expect_length(check_rows(c("sequence_updated", "removed"),
                           c("DROP01", "DROP01"), c("DROP01", "")), 0)
  ## completed, then merged into a name that is itself missing: reported
  expect_identical(check_rows(c("sequence_updated", "merged_into"),
                              c("DONE02", "DONE02"), c("DONE02", "MISSING01")),
                   c("DONE02 (sequence_updated)", "DONE02 (merged_into)"))
})
