## The longer cytochrome b reads: the bundled ones against the other tables of the
## release, and the reading of CytbExtended_<date>.fas on made-up files.

test_that("the bundled reads are those Genomic Resources lists outside GenBank", {
  reads <- extract_cytb_extended()
  resources <- extract_table("Genomic Resources")
  listed <- resources[resources$RESOURCE_TYPE %in% "cytb_extended" &
                        !resources$DATABASE %in% "GenBank", ]
  expect_s3_class(reads, "DNAbin")
  expect_setequal(names(reads), paste(listed$ACCESSION, listed$LINEAGE_NAME))
  expect_length(reads, nrow(listed))
  row <- match(names(reads), paste(listed$ACCESSION, listed$LINEAGE_NAME))
  expect_identical(unname(lengths(reads)), as.integer(listed$LENGTH_BP)[row])
  if (malavi_version() == "2026-12-18") expect_length(reads, 45L)
})

test_that("each bundled read contains the barcode of its lineage", {
  reads <- as.character(extract_cytb_extended())
  alignment <- as.character(extract_alignment())
  lineages <- vapply(strsplit(rownames(alignment), "_"), `[`, character(1), 2L)
  bases <- c("a", "c", "g", "t")
  for (name in names(reads)) {
    read <- reads[[name]]
    barcode <- alignment[match(sub("^\\S+ ", "", name), lineages), ]
    expect_gt(length(read), length(barcode))
    ## fewest differences over every position the barcode can have in the read,
    ## counting only the places where both have a determined base
    differences <- vapply(0:(length(read) - length(barcode)), function(shift) {
      part <- read[shift + seq_along(barcode)]
      sum(part != barcode & part %in% bases & barcode %in% bases)
    }, integer(1))
    expect_identical(min(differences), 0L, info = name)
  }
})

test_that("a release that is not bundled is an error", {
  expect_error(extract_cytb_extended("1999-01-01"), "not bundled")
})

test_that("the reads file is read whole, and refused unless it matches Genomic Resources", {
  read_reads <- malaviR:::.malavi_read_extended_reads
  fasta <- file.path(tempfile("reads_"), "CytbExtended_2026-12-01.fas")
  dir.create(dirname(fasta))
  ## two reads of equal length: they must stay a list, not become an alignment
  writeLines(c(">LAB1 TEST01", "ACGTA", "CGTN", ">LAB2 TEST02", "TTTTACGTA"), fasta)
  resources <- data.frame(
    LINEAGE_NAME  = c("TEST01", "TEST02", "TEST03", "TEST01"),
    RESOURCE_TYPE = c("cytb_extended", "cytb_extended", "cytb_extended", "mitogenome"),
    ACCESSION     = c("LAB1", "LAB2", "XX000001", "XX000002"),
    DATABASE      = c("Test lab", "Test lab", "GenBank", "GenBank"))
  reads <- read_reads(c("/x/MalAvi_2026-12-01.fas", fasta), "2026-12-01", resources)
  expect_identical(names(reads), c("LAB1 TEST01", "LAB2 TEST02"))
  expect_identical(paste(as.character(reads)[[1]], collapse = ""), "acgtacgtn")

  ## a missing file, a read without a row and a row without a read
  expect_error(read_reads("/x/MalAvi_2026-12-01.fas", "2026-12-01", resources),
               "differ in: LAB1 TEST01, LAB2 TEST02")
  expect_error(read_reads(fasta, "2026-12-01", resources[-2, ]), "differ in: LAB2 TEST02")
  expect_error(read_reads(fasta, "2026-12-01",
                          rbind(resources, data.frame(LINEAGE_NAME = "TEST04",
                                                      RESOURCE_TYPE = "cytb_extended",
                                                      ACCESSION = "LAB4", DATABASE = "Test lab"))),
               "differ in: LAB4 TEST04")
  ## no such reads in the release: an empty list
  none <- read_reads(character(0), "2026-09-15", resources[0, ])
  expect_s3_class(none, "DNAbin")
  expect_length(none, 0L)
})
