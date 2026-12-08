test_that("w128: the ZM4 strain key resolves to the species key (reference folder zymomonas_mobilis)", {
  expect_identical(organism_alias(c("Zymomonas mobilis", " zymomonas  mobilis zm4 ", "Zymomonas mobilis ZM4", "Homo sapiens")),
                   c("Zymomonas mobilis", "Zymomonas mobilis", "Zymomonas mobilis", "Homo sapiens"))
  expect_identical(reference_folder_name("Zymomonas mobilis"), "zymomonas_mobilis")
  expect_identical(reference_folder_name("Zymomonas mobilis ZM4"), "zymomonas_mobilis")
  expect_identical(reference_folder_name("Homo sapiens"), "homo_sapiens")
  expect_identical(organism_alias(character()), character())
  expect_identical(reference_assembly("Cryptococcus neoformans"), "GCF_000149245.1")
})
