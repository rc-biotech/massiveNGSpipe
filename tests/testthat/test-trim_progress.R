# Per-run trim progress files and the checklist's liveness labels (R/trim_progress.R).
# Case: Valen 2026-12-01, PRJNA634994-rattus_norvegicus showed "active ... no per-sample progress" for hours with
# nothing running, the same text as for 7 runs being worked on by the insert finder.

dead_pid <- function() {
  p <- 4000000L                                    # above pid_max on Linux: never alive
  while (pid_alive(p)) p <- p + 1L
  p
}

test_that("trim_progress_mark / read report phase, pid, host and liveness", {
  d <- tempfile("trim_"); dir.create(d)
  trim_progress_mark(d, "SRR1", "insert finder full")
  trim_progress_mark(d, "SRR2", "detect")
  p <- trim_progress_read(d)
  expect_setequal(p$run, c("SRR1", "SRR2"))
  expect_true(all(p$alive))
  expect_identical(p[run == "SRR1"]$phase, "insert finder full")
  expect_identical(p[run == "SRR1"]$pid, Sys.getpid())
  # finished runs (sample marker set) are left out
  expect_identical(trim_progress_read(d, exclude = "SRR1")$run, "SRR2")
  trim_progress_clear(d)
  expect_identical(nrow(trim_progress_read(d)), 0L)
  expect_identical(nrow(trim_progress_read(tempfile())), 0L)
})

test_that("trim_progress_label separates live, dead and other-host runs", {
  d <- tempfile("trim_"); dir.create(file.path(d, ".trim_progress"), recursive = TRUE)
  host <- Sys.info()[["nodename"]]
  now <- as.numeric(Sys.time())
  w <- function(run, phase, pid, h, age_min)
    writeLines(paste(phase, pid, h, sprintf("%.0f", now - age_min * 60), sep = "\t"),
               file.path(d, ".trim_progress", paste0(run, ".txt")))
  w("SRR1", "insert finder full", dead_pid(), host, 200)
  w("SRR2", "detect", dead_pid(), host, 210)
  lab <- trim_progress_label(trim_progress_read(d))
  expect_match(lab, "^NO LIVE PROCESS: 2 run\\(s\\) left by dead processes")
  expect_match(lab, "3.3 h ago")

  w("SRR3", "insert finder full", Sys.getpid(), host, 2)
  lab <- trim_progress_label(trim_progress_read(d))
  expect_match(lab, "^1 in progress: insert finder full 1, last phase change 2 min ago")
  expect_match(lab, "; 2 run\\(s\\) left by dead processes")
  expect_false(grepl("NO LIVE PROCESS", lab))

  w("SRR4", "trim pass", 1L, "some-other-node", 400)
  p <- trim_progress_read(d)
  expect_true(is.na(p[run == "SRR4"]$alive))
  expect_match(trim_progress_label(p), "1 on other host\\(s\\) some-other-node: trim pass 1, last phase change 6.7 h ago \\(stale\\?\\)")
  expect_identical(trim_progress_label(p[0]), NA_character_)
})

test_that("stage_worker_gone_note flags a dead stage worker from its heartbeat only", {
  s <- tempfile("session_"); dir.create(file.path(s, "stage_heartbeat"), recursive = TRUE)
  config <- list(session_dir = s, project = tempfile())
  f <- file.path(s, "stage_heartbeat", "pipe_trim_collapse.json")
  hb <- function(pid, phase = "round", host = Sys.info()[["nodename"]])
    writeLines(sprintf('{"stage": "pipe_trim_collapse", "pid": %d, "phase": "%s", "round": 3, "time_utc": "2026-12-01T20:00:00Z", "host": "%s"}',
                       pid, phase, host), f)
  expect_identical(stage_worker_gone_note(config, "pipe_trim_collapse"), NA_character_)   # no file
  hb(Sys.getpid()); expect_identical(stage_worker_gone_note(config, "pipe_trim_collapse"), NA_character_)
  hb(dead_pid()); expect_match(stage_worker_gone_note(config, "pipe_trim_collapse"), "^NO LIVE PROCESS: stage worker pid")
  hb(dead_pid(), phase = "exited"); expect_identical(stage_worker_gone_note(config, "pipe_trim_collapse"), NA_character_)
  hb(dead_pid(), host = "other-node"); expect_identical(stage_worker_gone_note(config, "pipe_trim_collapse"), NA_character_)
})

test_that("pipeline_checklist shows in-flight trim runs and dead ones instead of 'no per-sample progress'", {
  config <- fake_config(preset = "Ribo-seq", mode = "online", session_dir = tempfile("session_"))
  pipelines <- fake_pipelines()
  exp <- names(experiment_sample_counts(pipelines))
  trim_dir <- file.path(pipelines[[1]]$organisms[[1]]$conf[["bam"]], "trim")
  dir.create(trim_dir, recursive = TRUE)
  # trim not started (no sample marker); one run in the insert finder by a live process
  trim_progress_mark(trim_dir, "SRR001", "insert finder full")
  testthat::local_mocked_bindings(
    detect_drive = function(...) "/dev/fake",
    get_system_usage = function(...) list(CPU_Usage_Percent = 1, Memory_Usage_Percent = 1,
                                          Drive = "/dev/fake", Drive_Usage_Percent = "1%"))
  tab <- suppressMessages(pipeline_checklist(pipelines, config, print = FALSE))
  row <- tab[stage == "pipe_trim_collapse"]
  expect_identical(row$state, "running")
  expect_identical(row$active_done, 0L)
  expect_match(row$active_phase, "^1 in progress: insert finder full 1")
  expect_match(format_checklist(tab), "active: .*\\(0/2 samples, 1 in progress: insert finder full 1")

  # the same run left behind by a killed process
  writeLines(paste("insert finder full", dead_pid(), Sys.info()[["nodename"]],
                   sprintf("%.0f", as.numeric(Sys.time()) - 7200), sep = "\t"),
             file.path(trim_dir, ".trim_progress", "SRR001.txt"))
  row <- suppressMessages(pipeline_checklist(pipelines, config, print = FALSE))[stage == "pipe_trim_collapse"]
  expect_match(row$active_phase, "^NO LIVE PROCESS: 1 run\\(s\\) left by dead processes")
})
