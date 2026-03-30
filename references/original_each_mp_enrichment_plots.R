#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tibble)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(viridis)
  library(RColorBrewer)
  library(msigdbr)
})

base_dir <- if (dir.exists("/mnt/d/xunicpan/LUSCNMFCODEX")) {
  "/mnt/d/xunicpan/LUSCNMFCODEX"
} else {
  "D:/xunicpan/LUSCNMFCODEX"
}

input_root <- file.path(base_dir, "NMF_outputs")
output_root <- file.path(base_dir, "EACHMP")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

cell_types <- c("CD8Teff", "Treg", "CD8Tn", "Th2")

scRNA <- readRDS(file.path(base_dir, "v51.rds"))

msig_c5_bp <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP")
msig_h <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
pathways_c5 <- split(msig_c5_bp$gene_symbol, msig_c5_bp$gs_name)
pathways_h <- split(msig_h$gene_symbol, msig_h$gs_name)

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

combine_ora <- function(res_list, source_label) {
  out <- lapply(names(res_list), function(nm) {
    df <- res_list[[nm]]
    if (is.null(df) || nrow(df) == 0) return(NULL)
    df$MP <- nm
    df$source <- source_label
    df
  })
  dplyr::bind_rows(out)
}

make_mp_dotplot <- function(df, title, out_prefix, top_n = 12) {
  if (nrow(df) == 0) return(invisible(NULL))
  top_df <- df %>%
    slice_min(padj, n = top_n, with_ties = FALSE) %>%
    mutate(logp = -log10(padj + 1e-300))

  p <- ggplot(top_df, aes(x = logp, y = reorder(pathway, logp))) +
    geom_point(aes(size = overlap, color = logp), alpha = 0.9) +
    scale_color_viridis_c(option = "C") +
    scale_size_continuous(range = c(2.5, 7)) +
    labs(
      title = title,
      x = "-log10(adj p-value)",
      y = "Pathway"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0)
    )

  ggsave(paste0(out_prefix, "_dotplot.pdf"), p, width = 11.25, height = 9.75)
  ggsave(paste0(out_prefix, "_dotplot.png"), p, width = 11.25, height = 9.75, dpi = 300)
}

make_mp_barplot <- function(df, title, out_prefix, top_n = 12) {
  if (nrow(df) == 0) return(invisible(NULL))
  top_df <- df %>%
    slice_min(padj, n = top_n, with_ties = FALSE) %>%
    mutate(logp = -log10(padj + 1e-300))

  p <- ggplot(top_df, aes(x = reorder(pathway, logp), y = logp, fill = logp)) +
    geom_col(width = 0.8, alpha = 0.95) +
    coord_flip() +
    scale_fill_viridis_c(option = "A") +
    labs(
      title = title,
      x = "Pathway",
      y = "-log10(adj p-value)"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0)
    )

  ggsave(paste0(out_prefix, "_barplot.pdf"), p, width = 11.25, height = 9.75)
  ggsave(paste0(out_prefix, "_barplot.png"), p, width = 11.25, height = 9.75, dpi = 300)
}

all_mp_rows <- list()

for (ct in cell_types) {
  message("Processing: ", ct)
  out_dir <- file.path(output_root, ct)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  mp_rds <- file.path(input_root, paste0(ct, "_NMF"), "geneNMF_metaprograms.rds")
  if (!file.exists(mp_rds)) {
    stop("Missing file: ", mp_rds)
  }

  mp_obj <- readRDS(mp_rds)
  mp_genes <- mp_obj$metaprograms.genes

  mp_df <- tibble::enframe(mp_genes, name = "MP", value = "gene") %>%
    tidyr::unnest(cols = "gene") %>%
    group_by(MP) %>%
    mutate(rank = row_number()) %>%
    ungroup() %>%
    mutate(cell_type = ct) %>%
    select(cell_type, MP, rank, gene)

  all_mp_rows[[ct]] <- mp_df

  write_csv(mp_df, file.path(out_dir, paste0(ct, "_MP_genes.csv")))

  for (mp_name in unique(mp_df$MP)) {
    mp_one <- mp_df %>% filter(MP == mp_name)
    write_csv(mp_one, file.path(out_dir, paste0(ct, "_", mp_name, "_genes.csv")))
  }

  sc_subset <- subset(scRNA, Celltype..minor.lineage. == ct)
  universe_genes <- rownames(sc_subset)

  ora_c5 <- lapply(mp_genes, run_ora, universe_genes = universe_genes, pathways = pathways_c5)
  ora_h <- lapply(mp_genes, run_ora, universe_genes = universe_genes, pathways = pathways_h)

  ora_c5_df <- combine_ora(ora_c5, "C5_BP")
  ora_h_df <- combine_ora(ora_h, "H")

  write_csv(ora_c5_df, file.path(out_dir, "enrichment_C5_BP.csv"))
  write_csv(ora_h_df, file.path(out_dir, "enrichment_H.csv"))

  for (mp_name in names(mp_genes)) {
    mp_c5 <- ora_c5_df %>% filter(MP == mp_name)
    mp_h <- ora_h_df %>% filter(MP == mp_name)

    out_prefix_c5 <- file.path(out_dir, paste0(ct, "_", mp_name, "_C5_BP"))
    out_prefix_h <- file.path(out_dir, paste0(ct, "_", mp_name, "_H"))

    make_mp_dotplot(
      mp_c5,
      title = paste0(ct, " ", mp_name, " - C5 BP enrichment (ORA)"),
      out_prefix = out_prefix_c5
    )
    make_mp_barplot(
      mp_c5,
      title = paste0(ct, " ", mp_name, " - C5 BP enrichment (ORA)"),
      out_prefix = out_prefix_c5
    )

    make_mp_dotplot(
      mp_h,
      title = paste0(ct, " ", mp_name, " - Hallmark enrichment (ORA)"),
      out_prefix = out_prefix_h
    )
    make_mp_barplot(
      mp_h,
      title = paste0(ct, " ", mp_name, " - Hallmark enrichment (ORA)"),
      out_prefix = out_prefix_h
    )
  }
}

all_mp_df <- bind_rows(all_mp_rows)
write_csv(all_mp_df, file.path(output_root, "all_celltypes_MP_genes.csv"))
