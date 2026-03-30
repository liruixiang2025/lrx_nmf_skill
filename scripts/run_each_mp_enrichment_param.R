#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
params_file <- NULL

if (length(args) > 0) {
  i <- 1
  while (i <= length(args)) {
    if (args[[i]] == "--params" && i < length(args)) {
      params_file <- args[[i + 1]]
      i <- i + 2
    } else {
      stop("Unknown argument: ", args[[i]], call. = FALSE)
    }
  }
}

if (is.null(params_file) || !nzchar(params_file)) {
  stop("Required: --params <path>", call. = FALSE)
}

params_file <- normalizePath(params_file, winslash = "/", mustWork = TRUE)

stop(
  paste0(
    "run_each_mp_enrichment_param.R is deprecated and disabled.\n",
    "Use run_nmf_multi_param.R via scripts/run_nmf_in_env.sh or scripts/run_full_nmf_workflow_in_env.sh.\n",
    "Params: ", params_file
  ),
  call. = FALSE
)
