test_that("group signatures sort inputs and include mapper, membership and merge settings", {
  root <- withr::local_tempdir()
  paths <- file.path(root, c("library-a", "library-b"))
  writeLines("first", paths[1L]); writeLines("second", paths[2L])
  x <- list(paths = list(paths, paths[1L]),
            rows = data.table::data.table(experiment = "study", Run = c("SRR1", "SRR2"), input = "per_sample"))
  params <- list(keep_all_scores = FALSE)
  first <- group_input_signature(x, params)
  x$paths[[1L]] <- rev(paths)
  x$rows <- x$rows[2:1]
  expect_identical(group_input_signature(x, params), first)
  expect_false(identical(group_input_signature(x, list(keep_all_scores = TRUE)), first))
  x$paths[[2L]] <- paths[2L]
  expect_false(identical(group_input_signature(x, params), first))
  x$paths[[2L]] <- paths[1L]
  x$rows[1L, Run := "SRR3"]
  expect_false(identical(group_input_signature(x, params), first))
})

test_that("group builds reuse complete tracks and rebuild only changed or incomplete tracks", {
  skip_on_os("windows")
  withr::local_options(ORFik.derive_threads = 1L)
  root <- withr::local_tempdir()
  template <- ORFik::ORFik.template.experiment()
  template <- template[template$libtype == "RFP", ][1L, ]
  # A few synthetic P-sites on a chromosome in the shipped test reference.
  regions <- lapply(group_regions(), function(region) suppressMessages(ORFik::loadRegion(template, region)))
  tx <- regions[[match("cds", group_regions())]][[1L]][1L]
  sites <- data.table::data.table(seqnames = as.character(GenomicRanges::seqnames(tx)),
                                  start = as.integer(BiocGenerics::start(tx)) + 0:2,
                                  strand = as.character(GenomicRanges::strand(tx)), size = 28L, score = 1L)
  sites[, end := start]
  runs <- data.table::data.table(experiment = c("study-a", "study-b"),
                                 Run = c("SRR101", "SRR102"), cell = c("Alpha", "Beta"))
  input <- character(nrow(runs))
  for (i in seq_len(nrow(runs))) {
    d <- file.path(root, runs$experiment[i])
    ids <- runs$Run[i]
    if (i == 2L) ids <- c(ids, "SRR103")  # an unassigned run prevents use of the study pool
    u <- file.path(d, "unique_mappers")
    for (folder in c(d, u)) {
      f <- if (i == 1L) file.path(folder, "pshifted_merged", "RFP.ofst") else {
        file.path(folder, "pshifted", paste0(ids[1L], "_pshifted.ofst"))
      }
      dir.create(dirname(f), recursive = TRUE)
      fst::write_fst(sites[, .(seqnames, start, strand, size, score = score + as.integer(folder == u), end)], f)
    }
    input[i] <- file.path(d, "pshifted_merged", "RFP.ofst")
    for (id in ids) fst::write_fst(sites, file.path(d, paste0(id, ".ofst")))
    suppressMessages(ORFik::create.experiment(d, exper = runs$experiment[i], saveDir = root,
                                               libtype = rep("RFP", length(ids)), rep = seq_along(ids),
                                               txdb = template@txdb, fa = template@fafile))
  }
  out <- file.path(root, "tracks")
  orphan <- file.path(out, "cov_RLE", "Retired.covqs")
  dir.create(dirname(orphan), recursive = TRUE)
  writeLines("obsolete derived file without a manifest", orphan)
  build <- function(groups = runs, only = character()) {
    suppressMessages(build_group_tracks(groups, "cell", 1L, "tracks", out, only, exp_dir = root, parallel = FALSE))
  }
  manifest <- function() data.table::fread(file.path(out, "group_manifest.csv"))
  products <- function(label) {
    unlist(lapply(c(out, file.path(out, "unique_mappers")), group_track_paths, label = label), use.names = FALSE)
  }
  check_counts <- function() {
    df <- ORFik::read.experiment(file.path(root, "tracks.csv"), output.env = new.env())
    for (folder in c(out, file.path(out, "unique_mappers"))) {
      for (i in seq_along(group_regions())) {
        se <- ORFik::read_RDSQS(group_family_count_paths(folder)[i])
        expect_identical(as.character(se$condition), df$condition)
        for (j in seq_len(nrow(df))) {
          reads <- ORFik::fimport(file.path(folder, paste0(df$condition[j], ".ofst")))
          expect_equal(unname(SummarizedExperiment::assay(se)[, j]),
                       unname(ORFik::countOverlapsW(regions[[i]], reads, "score")))
        }
      }
    }
  }

  expect_identical(build(), c("Alpha", "Beta"))
  first <- manifest()
  expect_false(file.exists(orphan))
  expect_true(all(nchar(first$input_signature) == 64L))
  expect_identical(first$input, c("study_pool", "per_sample"))
  expect_equal(sum(fst::read_fst(file.path(out, "unique_mappers", "Beta.ofst"))$score), 6)
  expect_true(all(file.exists(c(products("Alpha"), products("Beta")))))
  alpha <- file_sig(products("Alpha")); beta <- file_sig(products("Beta"))
  shared <- file_sig(group_family_count_paths(out))
  check_counts()
  expect_identical(build(), character())
  expect_identical(file_sig(products("Alpha")), alpha)
  expect_identical(file_sig(products("Beta")), beta)
  expect_identical(file_sig(group_family_count_paths(out)), shared)

  sites[, score := 5L]
  fst::write_fst(sites, input[1L])
  expect_identical(build(), "Alpha")
  expect_false(identical(manifest()$input_signature[1L], first$input_signature[1L]))
  expect_identical(file_sig(products("Beta")), beta)
  expect_equal(sum(fst::read_fst(file.path(out, "Alpha.ofst"))$score), 15)
  check_counts()

  missing <- file.path(out, "unique_mappers", "bigwig", "Beta_reverse.bigWig")
  unlink(missing)
  alpha <- file_sig(products("Alpha"))
  expect_identical(build(), "Beta")
  expect_true(file.exists(missing))
  expect_identical(file_sig(products("Alpha")), alpha)
  expect_identical(manifest()$input_signature[2L], first$input_signature[2L])

  unlink(group_family_count_paths(out)[1L])
  beta <- file_sig(products("Beta"))
  expect_identical(build(), character())
  expect_true(file.exists(group_family_count_paths(out)[1L]))
  expect_identical(file_sig(products("Beta")), beta)

  # A legacy manifest can be upgraded with a partial rebuild.
  data.table::fwrite(manifest()[, .(group, file_label, experiment, Run, input)],
                     file.path(out, "group_manifest.csv"))
  beta_ofst <- file_sig(file.path(out, "Beta.ofst"))
  expect_identical(build(only = "Alpha"), "Alpha")
  expect_identical(file_sig(file.path(out, "Beta.ofst")), beta_ofst)
  expect_setequal(manifest()$group, c("Alpha", "Beta"))
  check_counts()

  expect_identical(build(runs[1L]), character())
  expect_false(any(file.exists(products("Beta"))))
  expect_identical(manifest()$group, "Alpha")
  check_counts()

  next_out <- file.path(root, "tracks-next")
  next_build <- function() {
    suppressMessages(build_group_tracks(runs[1L], "cell", 1L, "tracks-next", next_out,
                                      exp_dir = root, parallel = FALSE, previous_dir = out))
  }
  prior_track <- file.path(out, "Alpha.ofst")
  prior_md5 <- unname(tools::md5sum(prior_track))
  expect_identical(next_build(), character())
  expect_identical(unname(tools::md5sum(file.path(next_out, "Alpha.ofst"))), prior_md5)
  expect_identical(data.table::fread(file.path(next_out, "group_manifest.csv")), manifest())
  sites[, score := 3L]
  fst::write_fst(sites, input[1L])
  expect_identical(next_build(), "Alpha")
  expect_identical(unname(tools::md5sum(prior_track)), prior_md5)
  expect_identical(next_build(), character())

  # Outputs changed after the manifest was written are not certified by it.
  Sys.setFileTime(file.path(next_out, "unique_mappers", "Alpha.ofst"), Sys.time() + 120)
  expect_identical(next_build(), "Alpha")
  expect_identical(next_build(), character())

  # An unreadable manifest falls back to a rebuild instead of stopping.
  next_mf <- file.path(next_out, "group_manifest.csv")
  Sys.chmod(next_mf, "000")
  if (inherits(suppressWarnings(try(readLines(next_mf, 1L), silent = TRUE)), "try-error")) {
    expect_identical(suppressWarnings(next_build()), "Alpha")
    expect_true(all(nchar(data.table::fread(next_mf)$input_signature) == 64L))
  }

  # A failed copy from the previous release falls back to a rebuild.
  third_out <- file.path(root, "tracks-third")
  local_mocked_bindings(group_seed_track = function(...) stop("simulated link failure"))
  expect_identical(suppressMessages(build_group_tracks(runs[1L], "cell", 1L, "tracks-third", third_out,
                                                       exp_dir = root, parallel = FALSE, previous_dir = next_out)),
                   "Alpha")
  expect_true(all(file.exists(unlist(lapply(c(third_out, file.path(third_out, "unique_mappers")),
                                            group_track_paths, label = "Alpha")))))
})
