# Usage: MNGSP_RELEASE=<release> Rscript group_merge.R <group_column> <exp_base> <min_runs> [group ...]
# Deploy alongside release_config.R and group_merge_all.sh in release_tools.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(script), "release_config.R"))
args <- commandArgs(TRUE)[!grepl("^--", commandArgs(TRUE))]
if (length(args) < 3L) stop("Expected <group_column> <exp_base> <min_runs> [group ...]")
live_name <- paste0(args[2L], "-Homo_sapiens")
exp_name <- paste0(live_name, suffix)
massiveNGSpipe:::build_group_tracks(
  fread(file.path(rdir, "human_run_groups.csv")), args[1L], as.integer(args[3L]),
  exp_name, file.path(config$config["bam"], exp_name), only = args[-(1:3)],
  previous_dir = file.path(config$config["bam"], live_name)
)
