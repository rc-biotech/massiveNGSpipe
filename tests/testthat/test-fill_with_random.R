# fill_with_random() (R/pipeline_metadata.R)

test_that("fill_with_random auto-names duplicated samples instead of erroring", {
  t <- data.table::data.table(Run = paste0("R", 1:3), LIBRARYTYPE = "RFP", KEEP = NA, CHECKED = "", BATCH = "",
                              REPLICATE = "", TIMEPOINT = "", TISSUE = "", CELL_LINE = "", CONDITION = "", GENE = "",
                              FRACTION = "", INHIBITOR = "", BioProject = "P", ScientificName = "Homo sapiens")
  # '||' on whole columns errored in R >= 4.3 ("'length = 3' in coercion to 'logical(1)'")
  r <- suppressMessages(fill_with_random(NULL, t, upload_to_google = FALSE))
  expect_false(any(r$not_unique))
  expect_identical(r$FRACTION[1], "")
  expect_true(all(startsWith(r$FRACTION[2:3], "auto_")))
  expect_true(all(r$KEEP))
  # a set FRACTION is never overwritten
  t2 <- data.table::copy(t)[, FRACTION := c("", "", "mito")]
  r2 <- suppressMessages(fill_with_random(NULL, t2, upload_to_google = FALSE))
  expect_identical(r2$FRACTION[3], "mito")
  expect_false(any(r2$not_unique))
})
