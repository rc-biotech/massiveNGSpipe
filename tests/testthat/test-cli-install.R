# install_cli() (R/cli_install.R): fresh destination, existing link/file handling.

test_that("install_cli installs into a fresh destination without overwrite", {
  dest <- file.path(withr::local_tempdir(), "bin")
  src <- normalizePath(system.file("bin", "mngsp", package = "massiveNGSpipe"))
  link <- suppressMessages(install_cli(dest))
  expect_identical(link, file.path(dest, "mngsp"))
  expect_identical(normalizePath(link), src)
  # re-running is a no-op, still without overwrite
  expect_message(install_cli(dest), "already points to")
})

test_that("install_cli requires overwrite for an existing different link or file", {
  dest <- withr::local_tempdir()
  src <- normalizePath(system.file("bin", "mngsp", package = "massiveNGSpipe"))
  other <- file.path(dest, "other"); writeLines("x", other)
  link <- file.path(dest, "mngsp")
  file.symlink(other, link)
  expect_error(install_cli(dest), "overwrite = TRUE")
  expect_identical(normalizePath(link), normalizePath(other))
  suppressMessages(install_cli(dest, overwrite = TRUE))
  expect_identical(normalizePath(link), src)

  file2 <- file.path(dest, "mngsp2"); writeLines("regular", file2)
  expect_error(install_cli(dest, name = "mngsp2"), "overwrite = TRUE")
  expect_identical(readLines(file2), "regular")
  suppressMessages(install_cli(dest, name = "mngsp2", overwrite = TRUE))
  expect_identical(normalizePath(file2), src)

  dir.create(file.path(dest, "mngsp3"))
  expect_error(install_cli(dest, name = "mngsp3", overwrite = TRUE), "is a directory")
})
