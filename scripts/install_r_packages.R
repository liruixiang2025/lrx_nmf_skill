#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript install_r_packages.R <packages.txt> [r_libs_user] [cran_mirror]")
}

pkg_file <- args[[1]]
r_libs_user <- ifelse(length(args) >= 2, args[[2]], "")
cran_mirror <- ifelse(length(args) >= 3, args[[3]], "https://cloud.r-project.org")

if (r_libs_user != "") {
  dir.create(r_libs_user, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(r_libs_user, .libPaths()))
}

read_specs <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  out <- trimws(lines)
  out <- out[out != ""]
  out <- out[!startsWith(out, "#")]
  out
}

is_installed <- function(pkg_name) {
  suppressWarnings(requireNamespace(pkg_name, quietly = TRUE))
}

ensure_cran_pkg <- function(pkg_name) {
  if (is_installed(pkg_name)) {
    message("[OK] Already installed: ", pkg_name)
    return(TRUE)
  }
  message("[INFO] Installing CRAN package: ", pkg_name)
  tryCatch(
    {
      old_timeout <- getOption("timeout")
      options(timeout = max(as.numeric(old_timeout), 600))
      on.exit(options(timeout = old_timeout), add = TRUE)
      install.packages(pkg_name, repos = cran_mirror, dependencies = TRUE)
      is_installed(pkg_name)
    },
    error = function(e) {
      message("[WARN] CRAN install failed for ", pkg_name, ": ", conditionMessage(e))
      FALSE
    }
  )
}

ensure_biocmanager <- function() {
  if (!is_installed("BiocManager")) {
    ok <- ensure_cran_pkg("BiocManager")
    if (!ok) return(FALSE)
  }
  TRUE
}

ensure_remotes <- function() {
  if (!is_installed("remotes")) {
    ok <- ensure_cran_pkg("remotes")
    if (!ok) return(FALSE)
  }
  TRUE
}

install_spec <- function(spec) {
  if (startsWith(spec, "url::")) {
    url <- sub("^url::", "", spec)
    if (url == "") return(FALSE)
    pkg_guess <- basename(url)
    pkg_guess <- sub("_.*$", "", pkg_guess)
    message("[INFO] Installing package from URL: ", url)
    ok <- TRUE
    tryCatch(
      {
        old_timeout <- getOption("timeout")
        options(timeout = max(as.numeric(old_timeout), 600))
        on.exit(options(timeout = old_timeout), add = TRUE)
        install.packages(url, repos = NULL, type = "source")
      },
      error = function(e) {
        message("[WARN] URL install failed for ", url, ": ", conditionMessage(e))
        ok <<- FALSE
      }
    )
    return(ok && is_installed(pkg_guess))
  }

  if (startsWith(spec, "bioc::")) {
    pkg <- sub("^bioc::", "", spec)
    if (pkg == "") return(FALSE)
    if (is_installed(pkg)) {
      message("[OK] Already installed: ", pkg)
      return(TRUE)
    }
    if (!ensure_biocmanager()) return(FALSE)
    message("[INFO] Installing Bioconductor package: ", pkg)
    ok <- TRUE
    tryCatch(
      {
        BiocManager::install(pkg, ask = FALSE, update = FALSE)
      },
      error = function(e) {
        message("[WARN] Bioc install failed for ", pkg, ": ", conditionMessage(e))
        ok <<- FALSE
      }
    )
    return(ok && is_installed(pkg))
  }

  if (startsWith(spec, "github::")) {
    repo <- sub("^github::", "", spec)
    if (repo == "") return(FALSE)
    pkg_guess <- basename(sub("@.*$", "", repo))
    if (is_installed(pkg_guess)) {
      message("[OK] Already installed: ", pkg_guess)
      return(TRUE)
    }
    if (!ensure_remotes()) return(FALSE)
    message("[INFO] Installing GitHub package: ", repo)
    ok <- TRUE
    tryCatch(
      {
        remotes::install_github(repo, upgrade = "never", dependencies = TRUE)
      },
      error = function(e) {
        message("[WARN] GitHub install failed for ", repo, ": ", conditionMessage(e))
        ok <<- FALSE
      }
    )
    return(ok && is_installed(pkg_guess))
  }

  ensure_cran_pkg(spec)
}

specs <- read_specs(pkg_file)
if (length(specs) == 0) {
  message("[INFO] No extra R packages requested.")
  quit(save = "no", status = 0)
}

failed <- c()
for (spec in specs) {
  if (!install_spec(spec)) {
    failed <- c(failed, spec)
  }
}

if (length(failed) > 0) {
  message("[WARN] Some package specs failed: ", paste(failed, collapse = ", "))
  quit(save = "no", status = 1)
}

message("[OK] Requested R package specs installed.")

