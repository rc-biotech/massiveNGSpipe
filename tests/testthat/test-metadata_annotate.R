# pipeline_metadata_annotate() (R/pipeline_metadata.R)

annotate_input <- function(titles) {
  data.table::data.table(sample_title = titles, sample_source = "", LibraryName = "", LibraryStrategy = "OTHER",
                         study_accession = "P1", Submission = "S1", CONDITION = "")
}

test_that("pipeline_metadata_annotate fills CONDITION also when no title is a knockout", {
  # x[-integer(0)] selects nothing: without a KO title, CONDITION was never filled from the titles
  a <- suppressMessages(capture.output(r <- pipeline_metadata_annotate(annotate_input(c("WT_ribo_rep1", "treated_ribo_rep1")))))
  expect_identical(r$CONDITION[1], "WT")
  # with a KO title: KO row labelled KO, the other rows from the title as before
  a <- suppressMessages(capture.output(r2 <- pipeline_metadata_annotate(annotate_input(c("WT_ribo_rep1", "METTL3_KO_ribo")))))
  expect_identical(r2$CONDITION, c("WT", "KO"))
  expect_identical(nrow(r2), 2L)
})
