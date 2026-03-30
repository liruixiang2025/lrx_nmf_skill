#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tibble)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(viridis)
  library(msigdbr)
})

base_dir <- if (dir.exists("/mnt/d/xunicpan/LUSCNMFCODEX")) {
  "/mnt/d/xunicpan/LUSCNMFCODEX"
} else {
  "D:/xunicpan/LUSCNMFCODEX"
}

eachmp_root <- file.path(base_dir, "EACHMP")
out_root <- file.path(base_dir, "jiaoji")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

cell_types <- c("CD8Teff", "Treg", "CD8Tn", "Th2")

keywords <- c(
  "APOPTOS", "CELL DEATH", "PROGRAMMED CELL DEATH", "NECROPTOS",
  "PYROPTOS", "FERROPTOS", "MITOCHONDRIAL", "CASPASE",
  "DEATH RECEPTOR", "FAS", "TNF", "BCL2", "P53", "INTRINSIC", "EXTRINSIC"
)
pattern <- paste(keywords, collapse = "|")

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

make_barplot <- function(df, title, out_prefix, top_n = 15) {
  if (nrow(df) == 0) return(invisible(NULL))
  top_df <- df %>%
    slice_min(padj, n = top_n, with_ties = FALSE) %>%
    mutate(logp = -log10(padj + 1e-300))

  p <- ggplot(top_df, aes(x = reorder(pathway, logp), y = logp, fill = logp)) +
    geom_col(width = 0.85) +
    coord_flip() +
    scale_fill_viridis_c(option = "A") +
    labs(title = title, x = "Pathway", y = "-log10(adj p-value)") +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0)
    )

  ggsave(paste0(out_prefix, "_barplot.pdf"), p, width = 11.25, height = 9.75)
  ggsave(paste0(out_prefix, "_barplot.png"), p, width = 11.25, height = 9.75, dpi = 300)
}

make_dotplot <- function(df, title, out_prefix, top_n = 15) {
  if (nrow(df) == 0) return(invisible(NULL))
  top_df <- df %>%
    slice_min(padj, n = top_n, with_ties = FALSE) %>%
    mutate(logp = -log10(padj + 1e-300))

  p <- ggplot(top_df, aes(x = logp, y = reorder(pathway, logp))) +
    geom_point(aes(size = overlap, color = logp), alpha = 0.9) +
    scale_color_viridis_c(option = "C") +
    scale_size_continuous(range = c(2.5, 7)) +
    labs(title = title, x = "-log10(adj p-value)", y = "Pathway") +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0)
    )

  ggsave(paste0(out_prefix, "_dotplot.pdf"), p, width = 11.25, height = 9.75)
  ggsave(paste0(out_prefix, "_dotplot.png"), p, width = 11.25, height = 9.75, dpi = 300)
}

scRNA <- readRDS(file.path(base_dir, "v51.rds"))
universe_genes <- rownames(scRNA)

msig_c5_bp <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP")
msig_h <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
pathways_c5 <- split(msig_c5_bp$gene_symbol, msig_c5_bp$gs_name)
pathways_h <- split(msig_h$gene_symbol, msig_h$gs_name)

selection_rows <- list()
selected_genes <- list()

for (ct in cell_types) {
  message("Selecting apoptosis MP for: ", ct)
  ct_dir <- file.path(eachmp_root, ct)

  c5_path <- file.path(ct_dir, "enrichment_C5_BP.csv")
  h_path <- file.path(ct_dir, "enrichment_H.csv")
  if (!file.exists(c5_path) || !file.exists(h_path)) {
    stop("Missing enrichment files in: ", ct_dir)
  }

  df_c5 <- readr::read_csv(c5_path, show_col_types = FALSE)
  df_h <- readr::read_csv(h_path, show_col_types = FALSE)

  df_c5$source <- "C5_BP"
  df_h$source <- "H"
  df_all <- bind_rows(df_c5, df_h)

  if (!"padj" %in% names(df_all)) {
    df_all$padj <- p.adjust(df_all$pval, method = "BH")
  }
  df_all$path_upper <- toupper(df_all$pathway)
  df_all$match <- grepl(pattern, df_all$path_upper)

  matched <- df_all %>% filter(match)

  fallback <- FALSE
  if (nrow(matched) == 0) {
    matched <- df_all
    fallback <- TRUE
  }

  per_mp_best <- matched %>%
    group_by(MP) %>%
    slice_min(padj, n = 1, with_ties = FALSE) %>%
    ungroup()

  best_row <- per_mp_best %>%
    slice_min(padj, n = 1, with_ties = FALSE) %>%
    mutate(cell_type = ct, fallback = fallback)

  selection_rows[[ct]] <- best_row

  genes_path <- file.path(ct_dir, paste0(ct, "_MP_genes.csv"))
  if (!file.exists(genes_path)) {
    stop("Missing MP genes file: ", genes_path)
  }

  genes_df <- readr::read_csv(genes_path, show_col_types = FALSE)
  mp_name <- best_row$MP[1]
  mp_genes <- genes_df %>%
    filter(MP == mp_name) %>%
    pull(gene)

  selected_genes[[ct]] <- unique(mp_genes)

  readr::write_lines(
    selected_genes[[ct]],
    file.path(out_root, paste0(ct, "_", mp_name, "_selected_genes.txt"))
  )
}

selection_df <- bind_rows(selection_rows) %>%
  select(cell_type, MP, pathway, source, pval, padj, fallback)
readr::write_csv(selection_df, file.path(out_root, "selected_mp_summary.csv"))

intersection_genes <- Reduce(intersect, selected_genes)
readr::write_lines(intersection_genes, file.path(out_root, "intersection_genes.txt"))

ora_c5 <- run_ora(intersection_genes, universe_genes, pathways_c5)
ora_h <- run_ora(intersection_genes, universe_genes, pathways_h)

readr::write_csv(ora_c5, file.path(out_root, "intersection_enrichment_C5_BP.csv"))
readr::write_csv(ora_h, file.path(out_root, "intersection_enrichment_H.csv"))

make_barplot(
  ora_c5,
  title = "Intersection gene set - C5 BP enrichment (ORA)",
  out_prefix = file.path(out_root, "intersection_C5_BP")
)
make_dotplot(
  ora_c5,
  title = "Intersection gene set - C5 BP enrichment (ORA)",
  out_prefix = file.path(out_root, "intersection_C5_BP")
)

make_barplot(
  ora_h,
  title = "Intersection gene set - Hallmark enrichment (ORA)",
  out_prefix = file.path(out_root, "intersection_H")
)
make_dotplot(
  ora_h,
  title = "Intersection gene set - Hallmark enrichment (ORA)",
  out_prefix = file.path(out_root, "intersection_H")
)
