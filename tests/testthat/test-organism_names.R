test_that("binomial standard: strains, varieties and subspecies drop to the species", {
  x <- c("Escherichia coli BL21", "Escherichia coli O157:H7 str. EDL933", "Bacillus subtilis subsp. subtilis str. 168",
         "Saccharomyces cerevisiae W303", "Streptomyces coelicolor A3(2)", "Schizosaccharomyces pombe 972h-",
         "Salmonella enterica subsp. enterica serovar Typhimurium str. SL1344", "Homo sapiens", "Echinochloa crus-galli")
  expect_identical(organism_name_standard(x),
                   c("Escherichia coli", "Escherichia coli", "Bacillus subtilis", "Saccharomyces cerevisiae",
                     "Streptomyces coelicolor", "Schizosaccharomyces pombe", "Salmonella enterica", "Homo sapiens",
                     "Echinochloa crus-galli"))
})

test_that("table decisions: strains, varieties, viruses and pseudo-binomials", {
  expect_identical(organism_name_standard(c("Zymomonas mobilis ZM4", "Cryptococcus neoformans var. grubii", "Sars cov2",
                                            "Porcine epidemic diarrhea virus", "Synechocystis", "synechocystis sp. PCC 6803")),
                   c("Zymomonas mobilis", "Cryptococcus neoformans", "Betacoronavirus pandemicum", "Alphacoronavirus porci",
                     "Synechocystis pcc6803", "Synechocystis pcc6803"))
  # names without a binomial that are not registered are left unchanged (never invented)
  expect_identical(organism_name_standard(c("Nostoc sp. PCC 7120", "synthetic construct", NA)),
                   c("Nostoc sp. PCC 7120", "synthetic construct", NA))
})

test_that("composites are normalised per part and accepted with a standard host", {
  expect_identical(organism_name_standard("Homo sapiens x Sars cov2"), "Homo sapiens x Betacoronavirus pandemicum")
  expect_true(organism_name_is_standard("Homo sapiens x Rozman 2025 ivt"))
  expect_false(organism_name_is_standard("Sars cov2"))
  expect_true(all(organism_name_is_standard(c("Synechocystis pcc6803", "Echinochloa crus-galli", "Betacoronavirus pandemicum"))))
  expect_false(any(organism_name_is_standard(c("Synechocystis", "Zymomonas mobilis ZM4", "homo sapiens", "Homo Sapiens", NA))))
})

test_that("organism_names_check warns by default and only normalises when asked", {
  x <- c("Homo sapiens", "Zymomonas mobilis ZM4", "Zymomonas mobilis ZM4")
  expect_message(w <- organism_names_check(x, mode = "warn"), "Zymomonas mobilis ZM4 -> Zymomonas mobilis \\(2\\)")
  expect_identical(as.character(w), x)
  expect_identical(attr(w, "nonstandard")$n, 2L)
  expect_message(nrm <- organism_names_check(x, mode = "normalize"), "normalised")
  expect_identical(as.character(nrm), c("Homo sapiens", "Zymomonas mobilis", "Zymomonas mobilis"))
  expect_silent(organism_names_check(c("Homo sapiens", "Mus musculus"), mode = "warn"))
  expect_identical(organism_names_check(x, mode = "off"), x)
  # composites keep their custom reference folder name
  expect_identical(as.character(suppressMessages(organism_names_check("Homo sapiens x Sars cov2", mode = "normalize"))),
                   "Homo sapiens x Sars cov2")
  # w128 swap: default mode is normalize (reference folders renamed to the binomial keys)
  withr::with_options(list(mngsp.organism_names = NULL),
                      expect_identical(as.character(suppressMessages(organism_names_check(x))),
                                       c("Homo sapiens", "Zymomonas mobilis", "Zymomonas mobilis")))
})

test_that("display names and species_info.csv", {
  expect_identical(organism_display_name(c("Betacoronavirus pandemicum", "Homo sapiens", "Synechocystis pcc6803")),
                   c("SARS-CoV-2", "Homo sapiens", "Synechocystis sp. PCC 6803"))
  d <- withr::local_tempdir()
  f <- species_info_write("Zymomonas mobilis ZM4", d, annotation = c(gtf = "/x/a.gff3", genome = "/x/a.fa"))
  info <- data.table::fread(f, colClasses = "character")
  expect_identical(info$scientific_name, "Zymomonas mobilis")
  expect_identical(info$species_taxid, "542")
  expect_identical(info$gtf_file, "a.gff3")
  expect_identical(names(info), species_info_columns())  # stable column set shared with species_info_generate.py
  gen <- "~/shared_workspace/open_workspace/claude-megafst/species_names_20261208/species_info_dryrun/species_info_all.tsv"
  if (file.exists(gen)) expect_identical(names(data.table::fread(gen, nrows = 1)), species_info_columns())
  writeLines("keep", f); species_info_write("Zymomonas mobilis", d)
  expect_identical(readLines(f), "keep")
})
