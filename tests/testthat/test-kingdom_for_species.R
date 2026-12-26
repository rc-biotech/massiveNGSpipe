test_that("get_kingdom_for_species sets the hard-coded kingdoms by name, not by position", {
  skip_if_not_installed("biomartr")
  local_mocked_bindings(ensembl_assembly_hits = function(x) data.frame(division = "EnsemblPlants"), .package = "biomartr")
  expect_identical(unname(get_kingdom_for_species("Saccharomyces cerevisiae")), "Fungi")
  expect_identical(unname(get_kingdom_for_species(c("Saccharomyces cerevisiae", "Aedes aegypti", "Zea mays"))),
                   c("Fungi", "v/Animalia", "Plants"))
})
