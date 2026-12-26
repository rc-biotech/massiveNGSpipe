# rpfdb organism names (R/pipeline_accessions.R)

test_that("rpfdb_org_name maps each organism to its own rpfdb name, in any order", {
  expect_identical(rpfdb_org_name(c("Mus musculus", "Homo sapiens")), c("Mouse", "Human"))
  expect_identical(rpfdb_org_name(c("Saccharomyces cerevisiae", "Escherichia coli")), c("S.cerevisiae", "E.coli"))
  expect_identical(rpfdb_org_name(c("Escherichia coli", "Danio rerio", "Plasmodium falciparum")),
                   c("E.coli", "Zebrafish", "P.falciparum"))
  expect_identical(rpfdb_org_name("Homo sapiens"), "Human")
  expect_identical(rpfdb_org_name(c("Human", "E.coli")), c("Human", "E.coli"))   # rpfdb names pass unchanged
})

test_that("accessions_to_use finds rpfdb studies of several organisms (also species with trailing spaces in the json)", {
  rp <- data.table::as.data.table(jsonlite::fromJSON(system.file("extdata", "rpfdb-studies.json", package = "massiveNGSpipe")))
  acc <- accessions_to_use(organisms = c("Mus musculus", "Homo sapiens", "Plasmodium falciparum"), massive_search = FALSE)
  expect_setequal(acc, unique(trimws(rp[trimws(Species) %in% c("Mouse", "Human", "P.falciparum")]$Study)))
  expect_true(any(trimws(rp$Species) == "P.falciparum"))
})
