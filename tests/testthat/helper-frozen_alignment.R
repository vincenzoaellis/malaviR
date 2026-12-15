## The alignment of MalAvi release 2026-09-15 (5,551 sequences, the 479-column frame),
## kept in fixtures/ so that answers known for that release stay tested after the
## bundled release changes. Pass it as `reference` (or `alignment`) together with
## window_first = 1.
frozen_alignment <- function() {
  readRDS(test_path("fixtures", "alignment_2026-09-15.rds"))
}
