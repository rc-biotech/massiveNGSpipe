# refresh_ortholog_species_index(): the RiboCrypt Ortholog index hook of the merge / collection steps

test_that("ortholog index hook skips without failing the step", {
  idx <- tempfile("orthoidx")
  cfg <- list(mode = "online", config = c(bam = tempdir(), exp = tempdir()))
  expect_message(st <- refresh_ortholog_species_index("Homo sapiens", cfg, out_dir = idx), "no index")
  expect_equal(st, "no index")
  expect_equal(refresh_ortholog_species_index("Homo sapiens", modifyList(cfg, list(mode = "local")), out_dir = idx),
               "not online")
  expect_equal(refresh_ortholog_species_index("Homo sapiens", cfg[-1], out_dir = idx), "not online")
  expect_equal(refresh_ortholog_species_index("Moneuplotes crassus", cfg, out_dir = idx), "no organisms")
  withr::with_options(list(massiveNGSpipe.ortholog_index_refresh = FALSE),
                      expect_equal(refresh_ortholog_species_index("Homo sapiens", cfg, out_dir = idx), "disabled"))
  # default location: <config bam>/ortholog_tables/ortholog_species_index
  expect_equal(formals(refresh_ortholog_species_index)$out_dir[[1]], quote(file.path))
})

test_that("ortholog index hook adds a missing organism, keeps the others, then reports up to date", {
  src <- Sys.getenv("RIBOCRYPT_TEST_SRC", "~/livemount/forks/RiboCrypt_wt_w165_integrate")
  seed <- "~/shared_workspace/open_workspace/claude-megafst/rc_ortholog_select_20261210/index_test"
  skip_if_not(dir.exists(path.expand(src)) && dir.exists(path.expand(seed)), "server-only (RiboCrypt checkout + test index)")
  skip_if_not(file.exists(file.path(ORFik::config()[["exp"]], "all_merged-Alphacoronavirus_porci.csv")), "no merged track")
  idx <- file.path(tempfile("orthoidx"), "ortholog_species_index")
  dir.create(dirname(idx)); file.copy(path.expand(seed), dirname(idx), recursive = TRUE)
  file.rename(file.path(dirname(idx), "index_test"), idx)
  before <- qs2::qs_read(file.path(idx, "ortholog_species_index.qs2"))$species$organism
  cfg <- list(mode = "online", config = ORFik::config())
  st <- refresh_ortholog_species_index("Alphacoronavirus porci", cfg, out_dir = idx, ribocrypt_src = src, timeout = 900)
  expect_equal(st, "refreshed: Alphacoronavirus porci")
  after <- qs2::qs_read(file.path(idx, "ortholog_species_index.qs2"))$species$organism
  expect_setequal(after, c(before, "Alphacoronavirus porci"))
  expect_equal(refresh_ortholog_species_index(c("Alphacoronavirus porci", "Danio rerio"), cfg, out_dir = idx,
                                              ribocrypt_src = src, timeout = 900), "up to date")
  # a timeout or a broken RiboCrypt source is reported, not raised
  expect_match(refresh_ortholog_species_index("Bos taurus", cfg, out_dir = idx, ribocrypt_src = tempfile("nosrc"),
                                              timeout = 120), "^failed: ")
  unlink(dirname(idx), recursive = TRUE)
})
