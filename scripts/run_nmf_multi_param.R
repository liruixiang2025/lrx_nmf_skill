#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tibble)
  library(GeneNMF)
  library(Seurat)
  library(ggplot2)
  library(Matrix)
  library(RcppML)
  library(viridis)
  library(readr)
  library(tidyr)
  library(dplyr)
  library(RColorBrewer)
})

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
params_base_dir <- dirname(params_file)

read_params <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  out <- list()
  for (line in lines) {
    line <- sub("\\r$", "", line)
    line <- trimws(line)
    if (line == "" || startsWith(line, "#")) next
    if (!grepl("=", line, fixed = TRUE)) next
    parts <- strsplit(line, "=", fixed = TRUE)[[1]]
    if (length(parts) < 2) next
    key <- trimws(parts[[1]])
    val <- trimws(paste(parts[-1], collapse = "="))
    val <- trimws(sub("\\s+#.*$", "", val))
    out[[key]] <- val
  }
  out
}

is_abs_path <- function(p) {
  grepl("^(/|[A-Za-z]:[\\\\/])", p)
}

resolve_path <- function(p, base_dir) {
  if (is.null(p) || !nzchar(p)) return(p)
  if (is_abs_path(p)) {
    return(normalizePath(p, winslash = "/", mustWork = FALSE))
  }
  normalizePath(file.path(base_dir, p), winslash = "/", mustWork = FALSE)
}

get_param <- function(params, key, default = NULL) {
  val <- params[[key]]
  if (is.null(val) || !nzchar(val)) default else val
}

to_bool <- function(x, default = FALSE) {
  if (is.null(x) || !nzchar(x)) return(default)
  v <- tolower(trimws(x))
  v %in% c("1", "true", "t", "yes", "y", "on")
}

to_int <- function(x, default = NA_integer_) {
  if (is.null(x) || !nzchar(x)) return(default)
  out <- suppressWarnings(as.integer(trimws(x)))
  ifelse(is.na(out), default, out)
}

to_num <- function(x, default = NA_real_) {
  if (is.null(x) || !nzchar(x)) return(default)
  out <- suppressWarnings(as.numeric(trimws(x)))
  ifelse(is.na(out), default, out)
}

parse_csv <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  vals <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
  vals[vals != ""]
}

parse_int_values <- function(x) {
  tokens <- parse_csv(x)
  out <- integer(0)
  for (tok in tokens) {
    if (grepl(":", tok, fixed = TRUE)) {
      se <- trimws(strsplit(tok, ":", fixed = TRUE)[[1]])
      if (length(se) == 2) {
        a <- suppressWarnings(as.integer(se[[1]]))
        b <- suppressWarnings(as.integer(se[[2]]))
        if (!is.na(a) && !is.na(b)) {
          if (a <= b) {
            out <- c(out, seq.int(a, b))
          } else {
            out <- c(out, seq.int(a, b, by = -1L))
          }
        }
      }
    } else {
      v <- suppressWarnings(as.integer(tok))
      if (!is.na(v)) out <- c(out, v)
    }
  }
  unique(out)
}

safe_write_lines <- function(path, lines) {
  con <- file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(lines, con = con, sep = "\n")
}

safe_write_tsv <- function(df, path) {
  if (is.null(df)) {
    df <- tibble::tibble()
  }
  readr::write_tsv(df, path)
}

reset_dir <- function(path) {
  if (is.null(path) || !nzchar(path)) return(invisible(NULL))
  if (dir.exists(path) || file.exists(path)) {
    unlink(path, recursive = TRUE, force = TRUE)
  }
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

sanitize_path_label <- function(x) {
  if (is.null(x) || !nzchar(x)) return("unnamed")
  y <- trimws(x)
  y <- gsub("[^A-Za-z0-9._-]+", "_", y)
  y <- gsub("_+", "_", y)
  y <- gsub("^_+|_+$", "", y)
  if (!nzchar(y)) "unnamed" else y
}

get_script_dir <- function() {
  cmd <- commandArgs(trailingOnly = FALSE)
  file_arg <- cmd[grepl("^--file=", cmd)]
  if (length(file_arg) == 0) {
    return(normalizePath(getwd(), winslash = "/", mustWork = FALSE))
  }
  script_path <- sub("^--file=", "", file_arg[[1]])
  normalizePath(dirname(script_path), winslash = "/", mustWork = FALSE)
}

load_seurat_input <- function(input_path, params, work_root, skill_dir) {
  ext <- tolower(tools::file_ext(input_path))
  if (ext %in% c("rdata", "rda")) {
    obj_name <- get_param(params, "rdata_object", "")
    env <- new.env(parent = emptyenv())
    load(input_path, envir = env)
    objs <- ls(env)
    if (length(objs) == 0) {
      stop("No objects found in RData: ", input_path, call. = FALSE)
    }
    pick <- NULL
    if (nzchar(obj_name) && (obj_name %in% objs)) {
      pick <- get(obj_name, envir = env)
    } else {
      seurat_objs <- objs[vapply(objs, function(nm) inherits(get(nm, envir = env), "Seurat"), logical(1))]
      if (length(seurat_objs) > 0) {
        pick <- get(seurat_objs[[1]], envir = env)
      } else {
        sce_objs <- objs[vapply(objs, function(nm) inherits(get(nm, envir = env), "SingleCellExperiment"), logical(1))]
        if (length(sce_objs) > 0 && exists("as.Seurat")) {
          pick <- tryCatch(
            Seurat::as.Seurat(get(sce_objs[[1]], envir = env)),
            error = function(e) NULL
          )
        }
      }
    }
    if (is.null(pick)) {
      stop(
        "No Seurat object found in RData. Available objects: ",
        paste(objs, collapse = ", "),
        call. = FALSE
      )
    }
    return(pick)
  }
  if (ext == "rds") {
    obj <- readRDS(input_path)
    if (inherits(obj, "Seurat")) return(obj)
    if (inherits(obj, "SingleCellExperiment") && exists("as.Seurat")) {
      return(Seurat::as.Seurat(obj))
    }
    stop("RDS is not a Seurat object. Provide Seurat RDS or set rdata_object.", call. = FALSE)
  }
  if (ext != "h5ad") {
    stop("Unsupported input extension: ", ext, ". Use .rds, .RData/.rda, or .h5ad.", call. = FALSE)
  }

  exporter <- file.path(skill_dir, "scripts", "export_h5ad_to_mtx.py")
  if (!file.exists(exporter)) {
    stop("Missing exporter script: ", exporter, call. = FALSE)
  }

  export_dir <- file.path(work_root, "_h5ad_export")
  dir.create(export_dir, recursive = TRUE, showWarnings = FALSE)

  matrix_source <- tolower(get_param(params, "h5ad_matrix_source", "X"))
  if (!(matrix_source %in% c("x", "raw"))) {
    matrix_source <- "x"
  }
  py_bin <- get_param(params, "runtime_python_bin", "python")
  cmd_args <- c(
    exporter,
    "--input", input_path,
    "--outdir", export_dir,
    "--matrix-source", ifelse(matrix_source == "raw", "raw", "X")
  )
  py_out <- tryCatch(
    system2(py_bin, args = cmd_args, stdout = TRUE, stderr = TRUE),
    error = function(e) {
      stop("Failed to run h5ad exporter with ", py_bin, ": ", conditionMessage(e), call. = FALSE)
    }
  )
  py_status <- attr(py_out, "status")
  if (!is.null(py_status) && py_status != 0) {
    stop(
      paste0("h5ad exporter failed (status=", py_status, "):\n", paste(py_out, collapse = "\n")),
      call. = FALSE
    )
  }

  mat <- Matrix::readMM(file.path(export_dir, "matrix.mtx"))
  mat <- as(mat, "CsparseMatrix")
  mat <- Matrix::t(mat)

  genes <- readr::read_tsv(
    file.path(export_dir, "genes.tsv"),
    col_names = FALSE,
    show_col_types = FALSE
  )[[1]]
  genes <- make.unique(as.character(genes))
  barcodes <- readr::read_tsv(
    file.path(export_dir, "barcodes.tsv"),
    col_names = FALSE,
    show_col_types = FALSE
  )[[1]]
  barcodes <- as.character(barcodes)

  if (nrow(mat) != length(genes) || ncol(mat) != length(barcodes)) {
    stop(
      "Exported matrix dimension mismatch. matrix=",
      nrow(mat), "x", ncol(mat),
      ", genes=", length(genes),
      ", barcodes=", length(barcodes),
      call. = FALSE
    )
  }

  rownames(mat) <- genes
  colnames(mat) <- barcodes

  obs_df <- readr::read_csv(file.path(export_dir, "obs.csv"), show_col_types = FALSE)
  if (!("cell_id" %in% colnames(obs_df))) {
    stop("obs.csv missing cell_id column", call. = FALSE)
  }
  obs_df <- as.data.frame(obs_df)
  rownames(obs_df) <- as.character(obs_df$cell_id)
  obs_df$cell_id <- NULL

  missing_meta <- setdiff(barcodes, rownames(obs_df))
  if (length(missing_meta) > 0) {
    stop("Metadata rows missing for ", length(missing_meta), " cells", call. = FALSE)
  }
  obs_df <- obs_df[barcodes, , drop = FALSE]

  seu <- Seurat::CreateSeuratObject(
    counts = mat,
    meta.data = obs_df,
    assay = "RNA",
    min.cells = 0,
    min.features = 0
  )
  seu <- tryCatch(
    {
      Seurat::DefaultAssay(seu) <- "RNA"
      Seurat::SetAssayData(seu, assay = "RNA", layer = "data", new.data = mat)
    },
    error = function(e) {
      Seurat::NormalizeData(seu, verbose = FALSE)
    }
  )
  seu
}

load_msigdb_sets <- function(species, c5_category, c5_subcategory, hallmark_category, gmt_c5, gmt_h) {
  if (is.null(species) || !nzchar(species)) {
    species <- "Homo sapiens"
  }

  if (nzchar(gmt_c5) || nzchar(gmt_h)) {
    if (!requireNamespace("fgsea", quietly = TRUE)) {
      stop("fgsea is required to load GMT files.", call. = FALSE)
    }
    if (nzchar(gmt_c5) && !file.exists(gmt_c5)) {
      stop("GMT file not found: ", gmt_c5, call. = FALSE)
    }
    if (nzchar(gmt_h) && !file.exists(gmt_h)) {
      stop("GMT file not found: ", gmt_h, call. = FALSE)
    }
    pathways_c5 <- if (nzchar(gmt_c5)) fgsea::gmtPathways(gmt_c5) else list()
    pathways_h <- if (nzchar(gmt_h)) fgsea::gmtPathways(gmt_h) else list()
    return(list(pathways_c5 = pathways_c5, pathways_h = pathways_h, source = "gmt"))
  }

  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("msigdbr is required when GMT files are not provided.", call. = FALSE)
  }

  msig_c5 <- tryCatch(
    msigdbr::msigdbr(species = species, collection = c5_category, subcollection = c5_subcategory),
    error = function(e) NULL
  )
  if (is.null(msig_c5)) {
    msig_c5 <- msigdbr::msigdbr(species = species, category = c5_category, subcategory = c5_subcategory)
  }

  msig_h <- tryCatch(
    msigdbr::msigdbr(species = species, collection = hallmark_category),
    error = function(e) NULL
  )
  if (is.null(msig_h)) {
    msig_h <- msigdbr::msigdbr(species = species, category = hallmark_category)
  }

  pathways_c5 <- split(msig_c5$gene_symbol, msig_c5$gs_name)
  pathways_h <- split(msig_h$gene_symbol, msig_h$gs_name)
  list(pathways_c5 = pathways_c5, pathways_h = pathways_h, source = "msigdbr")
}

flatten_gene_list <- function(gene_list) {
  tibble::enframe(gene_list, name = "program", value = "gene") |>
    tidyr::unnest(cols = "gene") |>
    dplyr::group_by(program) |>
    dplyr::mutate(rank = dplyr::row_number()) |>
    dplyr::ungroup()
}

flatten_weights <- function(weight_list) {
  out <- lapply(names(weight_list), function(nm) {
    w <- weight_list[[nm]]
    tibble::tibble(program = nm, gene = names(w), weight = as.numeric(w))
  })
  dplyr::bind_rows(out)
}

run_ora <- function(program_genes, universe_genes, pathways) {
  universe <- unique(universe_genes)
  program <- intersect(unique(program_genes), universe)
  M <- length(universe)
  n <- length(program)

  results <- lapply(names(pathways), function(pw) {
    geneset <- intersect(pathways[[pw]], universe)
    N <- length(geneset)
    if (N == 0 || n == 0) {
      return(NULL)
    }
    k <- length(intersect(program, geneset))
    pval <- phyper(k - 1, N, M - N, n, lower.tail = FALSE)
    data.frame(
      pathway = pw,
      pval = pval,
      overlap = k,
      size = N,
      stringsAsFactors = FALSE
    )
  })

  df <- dplyr::bind_rows(results)
  if (nrow(df) == 0) {
    return(df)
  }
  df$padj <- p.adjust(df$pval, method = "BH")
  df <- df[order(df$padj, df$pval), , drop = FALSE]
  df
}

combine_enrichment <- function(gsea_list, source_label) {
  out <- lapply(names(gsea_list), function(nm) {
    df <- gsea_list[[nm]]
    if (is.null(df) || nrow(df) == 0) return(NULL)
    df$MP <- nm
    df$source <- source_label
    df
  })
  dplyr::bind_rows(out)
}

empty_enrich_df <- function() {
  tibble::tibble(
    pathway = character(0),
    pval = numeric(0),
    overlap = integer(0),
    size = integer(0),
    padj = numeric(0),
    MP = character(0),
    source = character(0)
  )
}

get_top_terms <- function(df, n_terms) {
  if (is.null(df) || nrow(df) == 0) return(empty_enrich_df())
  out <- df |>
    dplyr::group_by(MP) |>
    dplyr::slice_min(padj, n = n_terms, with_ties = FALSE) |>
    dplyr::ungroup()
  out
}

make_mp_dotplot <- function(df, title, out_prefix, top_n = 12) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))

  top_df <- df |>
    dplyr::slice_min(padj, n = top_n, with_ties = FALSE) |>
    dplyr::mutate(logp = -log10(padj + 1e-300))

  p <- ggplot(top_df, aes(x = logp, y = reorder(pathway, logp))) +
    geom_point(aes(size = overlap, color = logp), alpha = 0.9) +
    scale_color_viridis_c(option = "C") +
    scale_size_continuous(range = c(2.5, 7)) +
    labs(title = title, x = "-log10(adj p-value)", y = "Pathway") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", hjust = 0))

  ggsave(paste0(out_prefix, "_dotplot.pdf"), p, width = 11.25, height = 9.75)
  ggsave(paste0(out_prefix, "_dotplot.png"), p, width = 11.25, height = 9.75, dpi = 300)
}

make_mp_barplot <- function(df, title, out_prefix, top_n = 12) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))

  top_df <- df |>
    dplyr::slice_min(padj, n = top_n, with_ties = FALSE) |>
    dplyr::mutate(logp = -log10(padj + 1e-300))

  p <- ggplot(top_df, aes(x = reorder(pathway, logp), y = logp, fill = logp)) +
    geom_col(width = 0.8, alpha = 0.95) +
    coord_flip() +
    scale_fill_viridis_c(option = "A") +
    labs(title = title, x = "Pathway", y = "-log10(adj p-value)") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "none", plot.title = element_text(face = "bold", hjust = 0))

  ggsave(paste0(out_prefix, "_barplot.pdf"), p, width = 11.25, height = 9.75)
  ggsave(paste0(out_prefix, "_barplot.png"), p, width = 11.25, height = 9.75, dpi = 300)
}

write_mp_genes_txt <- function(mp_genes, output_dir) {
  txt_dir <- file.path(output_dir, "MP_genes_txt")
  dir.create(txt_dir, recursive = TRUE, showWarnings = FALSE)

  count_rows <- lapply(names(mp_genes), function(mp) {
    genes <- unique(as.character(mp_genes[[mp]]))
    genes <- genes[!is.na(genes) & genes != ""]
    safe_write_lines(file.path(txt_dir, paste0(mp, ".txt")), genes)
    tibble::tibble(MP = mp, n_genes = length(genes))
  })

  dplyr::bind_rows(count_rows)
}

write_per_mp_enrichment <- function(df, output_dir, prefix) {
  mp_dir <- file.path(output_dir, "enrichment_by_MP", prefix)
  dir.create(mp_dir, recursive = TRUE, showWarnings = FALSE)

  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))

  for (mp in unique(df$MP)) {
    one <- df[df$MP == mp, , drop = FALSE]
    safe_write_tsv(one, file.path(mp_dir, paste0(mp, ".tsv")))
  }
}

plot_per_mp_enrichment <- function(df, figure_dir, source_label, cell_type, top_n_terms) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))

  fig_dir <- file.path(figure_dir, "enrichment_by_MP", source_label)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  for (mp in unique(df$MP)) {
    one <- df[df$MP == mp, , drop = FALSE]
    out_prefix <- file.path(fig_dir, mp)
    title <- paste0(cell_type, " ", mp, " - ", source_label, " enrichment (ORA)")
    make_mp_dotplot(one, title, out_prefix, top_n = top_n_terms)
    make_mp_barplot(one, title, out_prefix, top_n = top_n_terms)
  }
}

extract_mp_metrics <- function(geneNMF_metaprograms) {
  metrics <- geneNMF_metaprograms$metaprograms.metrics
  if (is.null(metrics) || nrow(metrics) == 0) {
    return(tibble::tibble(
      MP = character(0),
      sampleCoverage = numeric(0),
      silhouette = numeric(0),
      meanSimilarity = numeric(0),
      numberGenes = numeric(0),
      numberPrograms = numeric(0)
    ))
  }

  metrics <- as.data.frame(metrics)
  metrics$MP <- rownames(metrics)
  rownames(metrics) <- NULL

  for (nm in c("sampleCoverage", "silhouette", "meanSimilarity", "numberGenes", "numberPrograms")) {
    if (!(nm %in% colnames(metrics))) {
      metrics[[nm]] <- NA_real_
    }
  }

  dplyr::as_tibble(metrics) |>
    dplyr::select(MP, sampleCoverage, silhouette, meanSimilarity, numberGenes, numberPrograms)
}

score_stability <- function(mp_metrics, target_nmp) {
  if (is.null(mp_metrics) || nrow(mp_metrics) == 0) {
    return(list(
      stability_score = NA_real_,
      mean_sample_coverage = NA_real_,
      mean_similarity = NA_real_,
      mean_silhouette = NA_real_,
      mean_silhouette_scaled = NA_real_,
      avg_genes_per_mp = NA_real_,
      mp_count = 0L,
      mp_ratio = 0
    ))
  }

  cov_mean <- mean(mp_metrics$sampleCoverage, na.rm = TRUE)
  sim_mean <- mean(mp_metrics$meanSimilarity, na.rm = TRUE)
  sil_mean <- mean(mp_metrics$silhouette, na.rm = TRUE)
  sil_scaled <- pmin(pmax((sil_mean + 1) / 2, 0), 1)
  avg_genes <- mean(mp_metrics$numberGenes, na.rm = TRUE)
  mp_count <- nrow(mp_metrics)
  mp_ratio <- min(mp_count / max(target_nmp, 1), 1)

  # Weighted composite score for k selection.
  score <- (0.45 * cov_mean + 0.35 * sim_mean + 0.20 * sil_scaled) * mp_ratio

  list(
    stability_score = as.numeric(score),
    mean_sample_coverage = as.numeric(cov_mean),
    mean_similarity = as.numeric(sim_mean),
    mean_silhouette = as.numeric(sil_mean),
    mean_silhouette_scaled = as.numeric(sil_scaled),
    avg_genes_per_mp = as.numeric(avg_genes),
    mp_count = as.integer(mp_count),
    mp_ratio = as.numeric(mp_ratio)
  )
}

sweep_k_stability <- function(seu_list, params_nmf, k_candidates) {
  rows <- list()
  cache <- list()

  for (k in k_candidates) {
    message("  Sweeping k = ", k)
    nmf_res <- tryCatch(
      multiNMF(
        seu_list,
        assay = "RNA",
        slot = "data",
        k = k,
        L1 = c(0, 0),
        center = FALSE,
        nfeatures = params_nmf$nfeatures,
        seed = params_nmf$seed
      ),
      error = function(e) e
    )

    if (inherits(nmf_res, "error")) {
      rows[[length(rows) + 1]] <- tibble::tibble(
        k = as.integer(k),
        stability_score = NA_real_,
        mean_sample_coverage = NA_real_,
        mean_similarity = NA_real_,
        mean_silhouette = NA_real_,
        mean_silhouette_scaled = NA_real_,
        avg_genes_per_mp = NA_real_,
        mp_count = NA_integer_,
        mp_ratio = NA_real_,
        status = "failed",
        error = conditionMessage(nmf_res)
      )
      next
    }

    mp_res <- tryCatch(
      getMetaPrograms(
        nmf_res,
        nMP = params_nmf$nMP,
        max.genes = params_nmf$max_genes,
        hclust.method = "ward.D2",
        min.confidence = params_nmf$min_confidence
      ),
      error = function(e) e
    )

    if (inherits(mp_res, "error")) {
      rows[[length(rows) + 1]] <- tibble::tibble(
        k = as.integer(k),
        stability_score = NA_real_,
        mean_sample_coverage = NA_real_,
        mean_similarity = NA_real_,
        mean_silhouette = NA_real_,
        mean_silhouette_scaled = NA_real_,
        avg_genes_per_mp = NA_real_,
        mp_count = NA_integer_,
        mp_ratio = NA_real_,
        status = "failed",
        error = conditionMessage(mp_res)
      )
      next
    }

    mp_metrics <- extract_mp_metrics(mp_res)
    sc <- score_stability(mp_metrics, params_nmf$nMP)

    rows[[length(rows) + 1]] <- tibble::tibble(
      k = as.integer(k),
      stability_score = sc$stability_score,
      mean_sample_coverage = sc$mean_sample_coverage,
      mean_similarity = sc$mean_similarity,
      mean_silhouette = sc$mean_silhouette,
      mean_silhouette_scaled = sc$mean_silhouette_scaled,
      avg_genes_per_mp = sc$avg_genes_per_mp,
      mp_count = sc$mp_count,
      mp_ratio = sc$mp_ratio,
      status = "ok",
      error = ""
    )

    cache[[as.character(k)]] <- list(
      programs = nmf_res,
      metaprograms = mp_res,
      metrics = mp_metrics,
      score = sc
    )
  }

  score_tbl <- dplyr::bind_rows(rows)
  ok_tbl <- score_tbl |>
    dplyr::filter(status == "ok", is.finite(stability_score))

  best_k <- NA_integer_
  if (nrow(ok_tbl) > 0) {
    ok_tbl <- ok_tbl |>
      dplyr::arrange(dplyr::desc(stability_score), k)
    best_k <- ok_tbl$k[[1]]
  }

  list(scores = score_tbl, cache = cache, best_k = best_k)
}

params <- read_params(params_file)
script_dir <- get_script_dir()
skill_dir <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = FALSE)

user_lib <- get_param(params, "runtime_r_libs_user", "")
if (!is.null(user_lib) && nzchar(user_lib)) {
  user_lib <- resolve_path(user_lib, params_base_dir)
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(user_lib, .libPaths()))
}

input_path <- resolve_path(get_param(params, "input_path", get_param(params, "input_rds", "")), params_base_dir)
nmf_output_root <- resolve_path(get_param(params, "nmf_output_root", "NMF_outputs"), params_base_dir)
figure_output_root <- resolve_path(get_param(params, "figure_output_root", ""), params_base_dir)
gmt_c5_bp <- resolve_path(get_param(params, "gmt_c5_bp", ""), params_base_dir)
gmt_h <- resolve_path(get_param(params, "gmt_h", ""), params_base_dir)
skip_enrichment <- to_bool(get_param(params, "skip_enrichment", "false"), FALSE)

if (is.null(input_path) || !nzchar(input_path)) {
  stop("Missing input path. Set input_path (or input_rds) in params.", call. = FALSE)
}

dir.create(nmf_output_root, recursive = TRUE, showWarnings = FALSE)
file.copy(params_file, file.path(nmf_output_root, "used_nmf_params.txt"), overwrite = TRUE)
if (!is.null(figure_output_root) && nzchar(figure_output_root)) {
  dir.create(figure_output_root, recursive = TRUE, showWarnings = FALSE)
  file.copy(params_file, file.path(figure_output_root, "used_nmf_params.txt"), overwrite = TRUE)
}

cell_types <- parse_csv(get_param(params, "cell_types", "CD8Teff,Treg,CD8Tn,Th2"))
celltype_col <- get_param(params, "celltype_col", "Celltype..minor.lineage.")
split_by <- get_param(params, "split_by", "group")

k_values <- parse_int_values(get_param(params, "k_values", "3:7"))
if (length(k_values) == 0) stop("k_values resolved to empty list", call. = FALSE)

params_nmf <- list(
  k = k_values,
  nfeatures = to_int(get_param(params, "nfeatures", "2000"), 2000L),
  nMP = to_int(get_param(params, "nMP", "6"), 6L),
  max_genes = to_int(get_param(params, "max_genes", "150"), 150L),
  min_confidence = to_num(get_param(params, "min_confidence", "0.3"), 0.3),
  seed = to_int(get_param(params, "seed", "123"), 123L)
)

species <- get_param(params, "species", "Homo sapiens")
c5_category <- get_param(params, "c5_category", "C5")
c5_subcategory <- get_param(params, "c5_subcategory", "BP")
hallmark_category <- get_param(params, "hallmark_category", "H")
top_n_terms <- to_int(get_param(params, "top_n_terms", "12"), 12L)
auto_select_k <- to_bool(get_param(params, "auto_select_k", "true"), TRUE)
clean_celltype_output <- to_bool(get_param(params, "clean_celltype_output", "true"), TRUE)

enrichment_source <- "none"
enrichment_note <- "skip_enrichment=true"
pathways_c5 <- list()
pathways_h <- list()
do_enrichment <- FALSE

if (!skip_enrichment) {
  message("Loading pathway sets for enrichment")
  msig <- tryCatch(
    load_msigdb_sets(species, c5_category, c5_subcategory, hallmark_category, gmt_c5_bp, gmt_h),
    error = function(e) {
      message("[WARN] Failed to load pathway sets: ", conditionMessage(e))
      NULL
    }
  )

  if (!is.null(msig)) {
    pathways_c5 <- msig$pathways_c5
    pathways_h <- msig$pathways_h
    enrichment_source <- msig$source
    if (length(pathways_c5) == 0 && length(pathways_h) == 0) {
      enrichment_note <- "No pathways loaded"
      do_enrichment <- FALSE
    } else {
      enrichment_note <- "Pathways loaded"
      do_enrichment <- TRUE
    }
  } else {
    enrichment_note <- "Pathway loading failed; enrichment skipped"
  }
}

message("Loading data: ", input_path)
scRNA <- load_seurat_input(input_path, params, nmf_output_root, skill_dir)

if (!(celltype_col %in% colnames(scRNA@meta.data))) {
  stop("celltype_col not found in metadata: ", celltype_col, call. = FALSE)
}
if (!(split_by %in% colnames(scRNA@meta.data))) {
  message("split_by not found in metadata: ", split_by, ". Creating a single split group.")
  scRNA[[split_by]] <- "sample_1"
}

if (length(cell_types) == 1 && tolower(cell_types[[1]]) == "auto") {
  v <- as.character(scRNA[[celltype_col, drop = TRUE]])
  cell_types <- sort(unique(v[!is.na(v) & v != ""]))
}
if (length(cell_types) == 0) {
  stop("No cell types resolved. Check cell_types and celltype_col.", call. = FALSE)
}

run_nmf_celltype <- function(sc, cell_type, params_nmf, output_dir, figure_dir, pathways_c5, pathways_h, do_enrichment, top_n_terms, auto_select_k, clean_celltype_output) {
  if (is.null(figure_dir) || !nzchar(figure_dir)) {
    figure_dir <- output_dir
  }
  if (clean_celltype_output) {
    out_norm <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
    fig_norm <- normalizePath(figure_dir, winslash = "/", mustWork = FALSE)
    reset_dir(output_dir)
    if (!identical(fig_norm, out_norm)) {
      reset_dir(figure_dir)
    } else {
      dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
    }
  } else {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  }

  meta_vec <- sc[[celltype_col, drop = TRUE]]
  cells <- colnames(sc)[!is.na(meta_vec) & meta_vec == cell_type]
  if (length(cells) == 0) {
    stop("No cells found for cell type: ", cell_type)
  }

  sc_subset <- subset(sc, cells = cells)
  seu_list <- SplitObject(sc_subset, split.by = split_by)

  k_candidates <- sort(unique(as.integer(params_nmf$k)))
  if (length(k_candidates) == 0) {
    stop("No valid k candidates found.", call. = FALSE)
  }

  selected_k <- k_candidates[[1]]
  selected_score <- NA_real_
  k_scores <- tibble::tibble()
  cached_pick <- NULL

  if (auto_select_k && length(k_candidates) > 1) {
    sweep <- sweep_k_stability(seu_list, params_nmf, k_candidates)
    k_scores <- sweep$scores
    safe_write_tsv(k_scores, file.path(output_dir, "k_stability_scores.tsv"))

    if (is.na(sweep$best_k)) {
      stop("All k candidates failed during sweep for cell type: ", cell_type, call. = FALSE)
    }

    selected_k <- as.integer(sweep$best_k)
    cached_pick <- sweep$cache[[as.character(selected_k)]]
    selected_score <- k_scores$stability_score[match(selected_k, k_scores$k)]
  } else {
    selected_k <- k_candidates[[1]]
  }

  if (!auto_select_k && length(k_candidates) > 1) {
    message("auto_select_k=false with multiple k values. Using first k: ", selected_k)
  } else if (length(k_candidates) == 1) {
    message("Using single k candidate for ", cell_type, ": ", selected_k)
  } else {
    message("Selected k for ", cell_type, ": ", selected_k, " (score=", signif(selected_score, 4), ")")
  }

  if (!is.null(cached_pick)) {
    geneNMF_programs <- cached_pick$programs
    geneNMF_metaprograms <- cached_pick$metaprograms
    mp_metrics <- cached_pick$metrics
  } else {
    geneNMF_programs <- multiNMF(
      seu_list,
      assay = "RNA",
      slot = "data",
      k = selected_k,
      L1 = c(0, 0),
      center = FALSE,
      nfeatures = params_nmf$nfeatures,
      seed = params_nmf$seed
    )

    geneNMF_metaprograms <- getMetaPrograms(
      geneNMF_programs,
      nMP = params_nmf$nMP,
      max.genes = params_nmf$max_genes,
      hclust.method = "ward.D2",
      min.confidence = params_nmf$min_confidence
    )
    mp_metrics <- extract_mp_metrics(geneNMF_metaprograms)
  }

  saveRDS(geneNMF_programs, file.path(output_dir, "geneNMF_programs.rds"))
  saveRDS(geneNMF_metaprograms, file.path(output_dir, "geneNMF_metaprograms.rds"))

  mp_genes <- geneNMF_metaprograms$metaprograms.genes
  mp_weights <- geneNMF_metaprograms$metaprograms.genes.weights

  if (is.null(mp_genes) || length(mp_genes) == 0) {
    stop("No metaprograms.genes generated for cell type: ", cell_type)
  }

  gene_df <- flatten_gene_list(mp_genes)
  weight_df <- flatten_weights(mp_weights)

  safe_write_tsv(gene_df, file.path(output_dir, "metaprograms_genes.tsv"))
  safe_write_tsv(weight_df, file.path(output_dir, "metaprograms_gene_weights.tsv"))

  mp_gene_counts <- write_mp_genes_txt(mp_genes, output_dir)
  safe_write_tsv(mp_gene_counts, file.path(output_dir, "mp_gene_counts.tsv"))
  safe_write_tsv(mp_metrics, file.path(output_dir, "selected_k_metaprogram_metrics.tsv"))
  safe_write_lines(file.path(output_dir, "selected_k.txt"), as.character(selected_k))

  gsea_c5_df <- empty_enrich_df()
  gsea_h_df <- empty_enrich_df()

  if (do_enrichment && length(pathways_c5) > 0) {
    gsea_c5 <- lapply(mp_genes, function(program) {
      run_ora(program_genes = program, universe_genes = rownames(sc_subset), pathways = pathways_c5)
    })
    gsea_c5_df <- combine_enrichment(gsea_c5, "C5_BP")
    if (is.null(gsea_c5_df) || nrow(gsea_c5_df) == 0) gsea_c5_df <- empty_enrich_df()
  }

  if (do_enrichment && length(pathways_h) > 0) {
    gsea_h <- lapply(mp_genes, function(program) {
      run_ora(program_genes = program, universe_genes = rownames(sc_subset), pathways = pathways_h)
    })
    gsea_h_df <- combine_enrichment(gsea_h, "H")
    if (is.null(gsea_h_df) || nrow(gsea_h_df) == 0) gsea_h_df <- empty_enrich_df()
  }

  safe_write_tsv(gsea_c5_df, file.path(output_dir, "enrichment_C5_BP.tsv"))
  safe_write_tsv(gsea_h_df, file.path(output_dir, "enrichment_H.tsv"))

  write_per_mp_enrichment(gsea_c5_df, output_dir, "C5_BP")
  write_per_mp_enrichment(gsea_h_df, output_dir, "H")

  top_c5 <- get_top_terms(gsea_c5_df, top_n_terms)
  top_h <- get_top_terms(gsea_h_df, top_n_terms)
  safe_write_tsv(top_c5, file.path(output_dir, "top_terms_C5_BP.tsv"))
  safe_write_tsv(top_h, file.path(output_dir, "top_terms_H.tsv"))
  plot_per_mp_enrichment(gsea_c5_df, figure_dir, "C5_BP", cell_type, top_n_terms)
  plot_per_mp_enrichment(gsea_h_df, figure_dir, "H", cell_type, top_n_terms)

  pdf(file.path(figure_dir, "metaprogram_similarity_heatmap.pdf"), width = 7, height = 7)
  print(plotMetaPrograms(geneNMF_metaprograms, similarity.cutoff = c(0.1, 1)))
  dev.off()

  png(file.path(figure_dir, "metaprogram_similarity_heatmap.png"), width = 1400, height = 1400, res = 200)
  print(plotMetaPrograms(geneNMF_metaprograms, similarity.cutoff = c(0.1, 1)))
  dev.off()

  readme_lines <- c(
    "Outputs:",
    "- selected_k.txt: chosen k for this cell type",
    "- k_stability_scores.tsv: k sweep scores and components",
    "- selected_k_metaprogram_metrics.tsv: metrics of MPs at chosen k",
    "- geneNMF_programs.rds: raw NMF programs per split sample",
    "- geneNMF_metaprograms.rds: merged metaprograms",
    "- metaprograms_genes.tsv: MP gene lists with ranks",
    "- metaprograms_gene_weights.tsv: MP gene weights",
    "- MP_genes_txt/*.txt: one gene per line for each MP",
    "- mp_gene_counts.tsv: gene counts per MP",
    "- enrichment_C5_BP.tsv / enrichment_H.tsv: enrichment tables across MPs",
    "- enrichment_by_MP/C5_BP/*.tsv: per-MP C5 BP enrichment",
    "- enrichment_by_MP/H/*.tsv: per-MP Hallmark enrichment",
    "- enrichment_by_MP/C5_BP/*_dotplot.* and *_barplot.*: per-MP C5 BP figures",
    "- enrichment_by_MP/H/*_dotplot.* and *_barplot.*: per-MP Hallmark figures",
    "- top_terms_C5_BP.tsv / top_terms_H.tsv: top enriched pathways per MP",
    "- metaprogram_similarity_heatmap.pdf/png",
    "",
    "Tuning knobs:",
    paste0("- k_values = ", paste(k_candidates, collapse = ",")),
    paste0("- selected_k = ", selected_k),
    paste0("- nMP = ", params_nmf$nMP),
    paste0("- max_genes = ", params_nmf$max_genes),
    paste0("- min_confidence = ", params_nmf$min_confidence),
    "",
    "Stability score formula:",
    "- score = (0.45*mean(sampleCoverage) + 0.35*mean(meanSimilarity) + 0.20*scaled(mean(silhouette))) * mp_ratio",
    "- mp_ratio = min(found_MP_count / target_nMP, 1)"
  )
  safe_write_lines(file.path(output_dir, "README.txt"), readme_lines)

  if (nrow(k_scores) == 0) {
    sc_single <- score_stability(mp_metrics, params_nmf$nMP)
    k_scores <- tibble::tibble(
      k = as.integer(selected_k),
      stability_score = sc_single$stability_score,
      mean_sample_coverage = sc_single$mean_sample_coverage,
      mean_similarity = sc_single$mean_similarity,
      mean_silhouette = sc_single$mean_silhouette,
      mean_silhouette_scaled = sc_single$mean_silhouette_scaled,
      avg_genes_per_mp = sc_single$avg_genes_per_mp,
      mp_count = sc_single$mp_count,
      mp_ratio = sc_single$mp_ratio,
      status = "ok",
      error = ""
    )
    safe_write_tsv(k_scores, file.path(output_dir, "k_stability_scores.tsv"))
    selected_score <- sc_single$stability_score
    message("Stability score for selected k=", selected_k, ": ", signif(selected_score, 4))
  }

  list(
    cell_type = cell_type,
    output_dir = output_dir,
    figure_dir = figure_dir,
    n_cells = length(cells),
    n_mp = length(mp_genes),
    selected_k = as.integer(selected_k),
    selected_k_score = as.numeric(selected_score)
  )
}

results <- list()
errors <- list()

for (ct in cell_types) {
  message("Running NMF for cell type: ", ct)
  ct_dirname <- paste0(sanitize_path_label(ct), "_NMF")
  out_dir <- file.path(nmf_output_root, ct_dirname)
  fig_dir <- if (!is.null(figure_output_root) && nzchar(figure_output_root)) {
    file.path(figure_output_root, "NMF_outputs", ct_dirname)
  } else {
    out_dir
  }

  result <- tryCatch(
    run_nmf_celltype(scRNA, ct, params_nmf, out_dir, fig_dir, pathways_c5, pathways_h, do_enrichment, top_n_terms, auto_select_k, clean_celltype_output),
    error = function(e) {
      errors[[ct]] <<- conditionMessage(e)
      NULL
    }
  )

  if (!is.null(result)) {
    results[[ct]] <- result
  }
}

run_summary <- tibble::tibble(
  cell_type = cell_types,
  status = ifelse(cell_types %in% names(results), "ok", "failed"),
  n_cells = vapply(cell_types, function(ct) {
    if (ct %in% names(results)) results[[ct]]$n_cells else NA_integer_
  }, integer(1)),
  n_mp = vapply(cell_types, function(ct) {
    if (ct %in% names(results)) results[[ct]]$n_mp else NA_integer_
  }, integer(1)),
  selected_k = vapply(cell_types, function(ct) {
    if (ct %in% names(results)) results[[ct]]$selected_k else NA_integer_
  }, integer(1)),
  selected_k_score = vapply(cell_types, function(ct) {
    if (ct %in% names(results)) results[[ct]]$selected_k_score else NA_real_
  }, numeric(1)),
  error = vapply(cell_types, function(ct) {
    if (ct %in% names(errors)) errors[[ct]] else ""
  }, character(1))
)

safe_write_tsv(run_summary, file.path(nmf_output_root, "run_summary.tsv"))

summary_lines <- c(
  "NMF workflow summary",
  paste0("Input: ", input_path),
  paste0("Cell types configured: ", paste(cell_types, collapse = ", ")),
  paste0("Cell types completed: ", paste(names(results), collapse = ", ")),
  paste0("k_values: ", paste(params_nmf$k, collapse = ",")),
  paste0("auto_select_k: ", auto_select_k),
  paste0("clean_celltype_output: ", clean_celltype_output),
  paste0("nMP: ", params_nmf$nMP),
  paste0("max_genes: ", params_nmf$max_genes),
  paste0("min_confidence: ", params_nmf$min_confidence),
  paste0("Enrichment source: ", enrichment_source),
  paste0("Enrichment note: ", enrichment_note),
  "",
  "Per cell type status:"
)

for (i in seq_len(nrow(run_summary))) {
  row <- run_summary[i, ]
  summary_lines <- c(
    summary_lines,
    paste0(
      row$cell_type,
      ": ",
      row$status,
      " (n_cells=", ifelse(is.na(row$n_cells), "NA", row$n_cells),
      ", n_mp=", ifelse(is.na(row$n_mp), "NA", row$n_mp),
      ", selected_k=", ifelse(is.na(row$selected_k), "NA", row$selected_k),
      ", k_score=", ifelse(is.na(row$selected_k_score), "NA", signif(row$selected_k_score, 4)),
      ")"
    )
  )
}

safe_write_lines(file.path(nmf_output_root, "workflow_summary.txt"), summary_lines)

message("Done. Outputs in: ", nmf_output_root)
