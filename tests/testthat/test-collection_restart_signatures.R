# Restart safety and stat signatures of the megafst / motif / frames / QC caches (review 2026-12-02: M1-M5).
# Crash injection replaces the fst fork's writers for a few calls (SerialParam, so the mocks are seen).

crash_after <- function(fun, n, env = parent.frame()) {
  real <- getExportedValue("fst", fun); calls <- 0L
  fake <- function(...) { calls <<- calls + 1L; if (calls > n) stop("injected crash"); real(...) }
  formals(fake) <- formals(real)   # megafst_rle_available() inspects the formals
  body(fake) <- quote({ calls <<- calls + 1L; if (calls > n) stop("injected crash")
                        do.call(real, as.list(match.call())[-1], envir = parent.frame()) })
  testthat::local_mocked_bindings(.package = "fst", .env = env, !!fun := fake)
}

setup_collection <- function(env = parent.frame(), n = 6) {
  dir <- withr::local_tempdir(.local_envir = env); runs <- paste0("SRR", seq_len(n))
  list(dir = dir, runs = runs, cov = fake_covrle_files(dir, runs), si = fake_seqinfo(), sp = BiocParallel::SerialParam())
}
upd <- function(x, runs, out, ...) suppressMessages(megafst_update(runs, x$cov[runs], x$si, out, tile_size = 2000,
  batch_size = 4, BPPARAM = x$sp, keep_free_gb = 1, compact_fraction = 1, ...))
# replace a library's covRle with different content (new inode, new ctime)
change_cov <- function(x, run, seed) {
  Sys.sleep(1.1)
  new <- fake_covrle_files(x$dir, run, seed = seed); stopifnot(identical(unname(new), unname(x$cov[run])))
}
full_reference <- function(x, runs) {
  tmp <- withr::local_tempdir(); legacy_pages(x$cov[runs], runs, x$si, file.path(tmp, "ref"), tile = 2000)
}

test_that("file_sig sees a replaced file even when size and mtime are preserved (rsync -t, cp -p)", {
  d <- withr::local_tempdir(); f <- file.path(d, "a"); writeLines("aaaa", f)
  mt <- file.mtime(f); before <- file_sig(f); Sys.sleep(1.1)
  g <- file.path(d, "b"); writeLines("bbbb", g); Sys.setFileTime(g, mt); file.rename(g, f)   # same size, same mtime
  after <- file_sig(f)
  expect_identical(after$size, before$size); expect_identical(after$mtime, before$mtime)
  expect_true(after$ctime > before$ctime); expect_false(identical(after$inode, before$inode))
  expect_true(is.na(file_sig(file.path(d, "none"))$size))
})

test_that("megafst_plan flags a library whose ctime or inode changed although mtime and size did not", {
  lib <- data.table::data.table(Run = paste0("R", 1:4), cov_path = paste0("p", 1:4), cov_mtime = 1, cov_size = 1,
                                cov_ctime = 5, cov_inode = as.character(1:4))
  p <- list(format_version = 1, tile_size = 1, compress = 50, seq_names = "a", seq_lengths = 1,
            replaced_since_full = 0, appends_since_full = 0, tombstones = character())
  expect_identical(megafst_plan(lib, data.table::copy(lib), p, p)$mode, "none")
  n <- data.table::copy(lib); n[2, cov_ctime := 9]
  expect_identical(megafst_plan(lib, n, p, p)$replace, "R2")
  n <- data.table::copy(lib); n[3, cov_inode := "99"]
  expect_identical(megafst_plan(lib, n, p, p)$replace, "R3")
})

test_that("a manifest without ctime/inode is upgraded, not rebuilt; only inputs touched since it was written change", {
  x <- setup_collection(); out <- file.path(x$dir, "m")
  upd(x, x$runs, out)
  st <- megafst_load_state(out)
  # downgrade to the legacy pair (manifest + params, no ctime/inode)
  fst::write_fst(st$old[, .(Run, cov_path, cov_mtime, cov_size)], file.path(out, "megafst_manifest.fst"))
  saveRDS(st$params, file.path(out, "megafst_params.rds")); unlink(file.path(out, "megafst_state.rds"))
  expect_identical(upd(x, x$runs, out)$plan$mode, "none")
  expect_true(file.exists(file.path(out, "megafst_state.rds")))                     # migrated to the single file
  man <- fst::read_fst(file.path(out, "megafst_manifest.fst"), as.data.table = TRUE)  # + compatibility copy
  expect_true(all(c("cov_ctime", "cov_inode") %in% names(man)))
  # legacy manifest again; one input replaced afterwards with its old mtime restored
  fst::write_fst(st$old[, .(Run, cov_path, cov_mtime, cov_size)], file.path(out, "megafst_manifest.fst"))
  saveRDS(st$params, file.path(out, "megafst_params.rds")); unlink(file.path(out, "megafst_state.rds"))
  mt <- file.mtime(x$cov[["SRR2"]]); change_cov(x, "SRR2", seed = 77); Sys.setFileTime(x$cov[["SRR2"]], mt)
  plan <- upd(x, x$runs, out)$plan
  expect_identical(plan$replace, "SRR2")
  expect_identical(read_pages(out), full_reference(x, x$runs))
})

test_that("crash during an incremental add, then the input changes: no stale pages (M1)", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(n = 8); out <- file.path(x$dir, "m")
  upd(x, x$runs[1:6], out)
  local({
    crash_after("append_rle_columns_fst", 2)
    expect_error(upd(x, x$runs, out), "injected crash")
  })
  expect_true(file.exists(megafst_pending_path(out)))
  change_cov(x, "SRR7", seed = 701)
  res <- upd(x, x$runs, out)
  expect_identical(res$plan$mode, "incremental")
  expect_identical(read_pages(out), full_reference(x, x$runs))
  expect_false(file.exists(megafst_pending_path(out)))        # committed
  expect_identical(upd(x, x$runs, out)$plan$mode, "none")
})

test_that("crash during a replace pass, then another input change: all pages match a full build (M1)", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(); out <- file.path(x$dir, "m")
  upd(x, x$runs, out)
  change_cov(x, "SRR1", seed = 111)
  local({ crash_after("replace_rle_columns_fst", 2); expect_error(upd(x, x$runs, out), "injected crash") })
  change_cov(x, "SRR1", seed = 112)
  upd(x, x$runs, out)
  expect_identical(read_pages(out), full_reference(x, x$runs))
})

test_that("staged full rebuild: crash, input change, resume publishes no stale pages (M2)", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(); out <- file.path(x$dir, "m")
  local({ crash_after("write_rle_columns_fst", 3); expect_error(upd(x, x$runs, out, force = TRUE), "injected crash") })
  expect_true(file.exists(file.path(paste0(out, ".staging"), "megafst_staging.rds")))
  change_cov(x, "SRR1", seed = 301)
  res <- upd(x, x$runs, out, force = TRUE)
  expect_identical(res$plan$mode, "full")
  expect_identical(read_pages(out), full_reference(x, x$runs))
  expect_false(dir.exists(paste0(out, ".staging")))
})

test_that("staged full rebuild: crash, then a library is removed: staging is wiped, no stuck state (M3)", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(); out <- file.path(x$dir, "m")
  local({ crash_after("write_rle_columns_fst", 3); expect_error(upd(x, x$runs, out), "injected crash") })
  runs <- setdiff(x$runs, "SRR2")
  expect_no_error(upd(x, runs, out))
  expect_identical(read_pages(out), full_reference(x, runs))
  # staging left by an older version (no record) is discarded too
  out2 <- file.path(x$dir, "m2"); dir.create(paste0(out2, ".staging")); writeLines("x", file.path(paste0(out2, ".staging"), "coverage_chrA_part1_forward.fst"))
  expect_no_error(upd(x, x$runs, out2))
  expect_identical(read_pages(out2), full_reference(x, x$runs))
})

test_that("state is one file: tombstones and counters survive; the manifest/params pair is a compatible copy (M4)", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(n = 10); out <- file.path(x$dir, "m")
  upd(x, x$runs, out); upd(x, x$runs[-3], out)
  expect_identical(list.files(out, "^megafst_(state|manifest|params)"),
                   c("megafst_manifest.fst", "megafst_params.rds", "megafst_state.rds"))
  man <- fst::read_fst(file.path(out, "megafst_manifest.fst"), as.data.table = TRUE)
  expect_identical(man[, .(Run, cov_path, cov_mtime, cov_size)],
                   megafst_load_state(out)$old[, .(Run, cov_path, cov_mtime, cov_size)])
  expect_identical(readRDS(file.path(out, "megafst_params.rds"))$tombstones, "SRR3")
  st <- megafst_load_state(out)
  expect_identical(st$params$tombstones, "SRR3"); expect_false("SRR3" %in% st$old$Run)
  expect_true(all(c("cov_ctime", "cov_inode") %in% names(st$old)))
  expect_identical(upd(x, x$runs[-c(3, 5)], out)$plan$mode, "incremental")   # next change does not fail validation
})

test_that("megacovrle replaces a library whose ctime changed with preserved mtime", {
  skip_if_not_installed("qs2")
  x <- setup_collection(n = 3); files <- file.path(x$dir, c("f.qs", "r.qs"))
  expect_identical(suppressMessages(megacovrle_update(x$runs, x$cov, files, keep_free_gb = 1)), "full")
  expect_identical(suppressMessages(megacovrle_update(x$runs, x$cov, files, keep_free_gb = 1)), "none")
  mt <- file.mtime(x$cov[["SRR2"]]); change_cov(x, "SRR2", seed = 5); Sys.setFileTime(x$cov[["SRR2"]], mt)
  expect_identical(suppressMessages(megacovrle_update(x$runs, x$cov, files, keep_free_gb = 1)), "incremental")
  new <- ORFik:::read_RDSQS(files[1])
  expect_identical(new$SRR2, ORFik::f(ORFik:::read_RDSQS(x$cov[["SRR2"]])))
})

test_that("QC cache signatures include ctime and inode, and legacy signatures stay valid only if the cache is newer", {
  d <- withr::local_tempdir(); f <- file.path(d, "a.bam"); writeLines("x", f)
  sig <- qc_file_sig(f)
  expect_match(sig, "^[0-9]+ [0-9.]+ c[0-9.]+ i[0-9]+$")
  expect_true(qc_sig_match(sig, sig))
  legacy <- gsub(" c[^ ;]+ i[^ ;]+", "", sig)
  ct <- as.numeric(sub(".* c([0-9.]+) i.*", "\\1", sig))
  expect_true(qc_sig_match(legacy, sig, cache_mtime = ct + 10))      # cache written after the input last changed
  expect_false(qc_sig_match(legacy, sig, cache_mtime = ct - 10))     # input changed (ctime) after the cache: stale
  expect_false(qc_sig_match(legacy, sig))                            # unknown cache time: recompute
  expect_false(qc_sig_match("1 2", paste0("3 2 c1 i1")))             # size differs
  Sys.sleep(1.1); g <- file.path(d, "g"); writeLines("y", g); Sys.setFileTime(g, file.mtime(f)); file.rename(g, f)
  expect_false(qc_sig_match(sig, qc_file_sig(f)))                    # same size and mtime, replaced
})

test_that("frames cache: legacy signatures (no ctime/inode) are accepted only when the cache is newer than the input", {
  sig <- list(version = 1, annotation = "a", offsets = 1, files = "f", size = 1, mtime = 2, ctime = 100, inode = "7")
  old <- sig[c("version", "annotation", "offsets", "files", "size", "mtime")]
  cache <- withr::local_tempfile(); writeLines("x", cache)
  sig$ctime <- as.numeric(file.mtime(cache)) - 5; expect_true(frames_legacy_sig_ok(old, sig, cache))
  sig$ctime <- as.numeric(file.mtime(cache)) + 5; expect_false(frames_legacy_sig_ok(old, sig, cache))
  sig$ctime <- 0; expect_false(frames_legacy_sig_ok(c(old, ctime = 1), sig, cache))   # new-format entries compare by identical()
})

test_that("compatibility copy: an older version's newer manifest wins; a crash before the copy keeps the state", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(n = 6); out <- file.path(x$dir, "m")
  upd(x, x$runs[1:5], out)
  st <- megafst_load_state(out); mp <- file.path(out, "megafst_manifest.fst")
  # crash between the state commit and the copy: manifest older and different -> state used, copy repaired
  fst::write_fst(st$old[1:4], mp); Sys.setFileTime(mp, file.mtime(megafst_state_path(out)) - 60)
  expect_identical(megafst_load_state(out)$old$Run, st$old$Run)
  expect_identical(upd(x, x$runs[1:5], out)$plan$mode, "none")
  expect_identical(fst::read_fst(mp)$Run, st$old$Run)
  # an older package version appended SRR6 and wrote only the pair (newer than the state): the pair is used
  old_pages <- upd(x, x$runs, out); new_st <- megafst_load_state(out)
  saveRDS(list(lib = st$old, params = st$params, version = 2L), megafst_state_path(out))   # state left behind
  Sys.setFileTime(megafst_state_path(out), file.mtime(mp) - 60)
  expect_identical(megafst_load_state(out)$old$Run, x$runs)
  expect_identical(upd(x, x$runs, out)$plan$mode, "none")
  expect_identical(read_pages(out), full_reference(x, x$runs))
})

test_that("crash during an incremental add, then that library is dropped: rebuild, not stuck validation", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(n = 8); out <- file.path(x$dir, "m")
  upd(x, x$runs[1:6], out)
  local({ crash_after("append_rle_columns_fst", 2); expect_error(upd(x, x$runs, out), "injected crash") })
  runs <- x$runs[-8]
  res <- upd(x, runs, out)
  expect_identical(res$plan$mode, "full")
  expect_identical(read_pages(out), full_reference(x, runs))
  expect_false(file.exists(megafst_pending_path(out)))
  expect_identical(upd(x, runs, out)$plan$mode, "none")
})

test_that("staged full rebuild: a library first written by a resumed attempt, then dropped, wipes staging", {
  skip_if_not(megafst_rle_available())
  x <- setup_collection(n = 6); out <- file.path(x$dir, "m")
  local({ crash_after("write_rle_columns_fst", 3); expect_error(upd(x, x$runs[1:5], out, force = TRUE), "injected crash") })
  local({ crash_after("write_rle_columns_fst", 6); expect_error(upd(x, x$runs, out, force = TRUE), "injected crash") })
  expect_true("SRR6" %in% readRDS(file.path(paste0(out, ".staging"), "megafst_staging.rds"))$lib$Run)
  expect_no_error(upd(x, x$runs[1:5], out, force = TRUE))
  expect_identical(read_pages(out), full_reference(x, x$runs[1:5]))
})
