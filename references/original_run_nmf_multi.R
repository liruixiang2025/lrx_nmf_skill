#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tibble)
  library(GeneNMF)
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(Matrix)
  library(RcppML)
  library(viridis)
  library(msigdbr)
  library(fgsea)
  library(readr)
  library(tidyr)
  library(dplyr)
  library(ComplexHeatmap)
  library(gridExtra)
  library(RColorBrewer)
})

user_lib <- Sys.getenv("R_LIBS_USER", unset = "~/R/library")
user_lib <- path.expand(user_lib)
.libPaths(c(user_lib, .libPaths()))

base_dir <- "/mnt/d/xunicpan/LUSCNMFCODEX"
input_rds <- file.path(base_dir, "v51.rds")
output_root <- file.path(base_dir, "NMF_outputs")

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

cell_types <- c("CD8Teff", "Treg", "CD8Tn", "Th2")

params <- list(
  k = 3:7,
  nfeatures = 2000,
  nMP = 6,
  max_genes = 150,
  min_confidence = 0.3,
  seed = 123
)

apoptosis_keywords <- c(
  "APOPTOS", "CELL DEATH", "PROGRAMMED CELL DEATH", "NECROPTOS",
  "PYROPTOS", "FERROPTOS", "CASPASE", "FAS", "TNF", "P53",
  "BCL2", "MITOCHONDRIAL", "DEATH RECEPTOR"
)

safe_write_lines <- function(path, lines) {
  con <- file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(lines, con = con, sep = "\n")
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

combine_gsea <- function(gsea_list, source_label) {
  out <- lapply(names(gsea_list), function(nm) {
    df <- gsea_list[[nm]]
    if (is.null(df) || nrow(df) == 0) return(NULL)
    df$MP <- nm
    df$source <- source_label
    df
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
  df <- df[order(df$pval), , drop = FALSE]
  df
}

pick_apoptosis_programs <- function(gsea_c5_df, gsea_h_df) {
  df <- dplyr::bind_rows(gsea_c5_df, gsea_h_df)
  if (is.null(df) || nrow(df) == 0) {
    return(list(apop_df = NULL, apop_summary = NULL, main_mp = NA_character_))
  }
  df$pathway_upper <- toupper(df$pathway)
  df$apop_match <- vapply(df$pathway_upper, function(x) {
    any(vapply(apoptosis_keywords, function(k) grepl(k, x, fixed = FALSE), logical(1)))
  }, logical(1))
  apop_df <- df[df$apop_match, , drop = FALSE]
  if (nrow(apop_df) == 0) {
    return(list(apop_df = apop_df, apop_summary = NULL, main_mp = NA_character_))
  }
  apop_summary <- apop_df |>
    dplyr::group_by(MP) |>
    dplyr::slice_min(pval, n = 1, with_ties = FALSE) |>
    dplyr::ungroup()
  main_mp <- apop_summary$MP[which.min(apop_summary$pval)]
  list(apop_df = apop_df, apop_summary = apop_summary, main_mp = main_mp)
}

run_nmf_celltype <- function(sc, cell_type, params, output_dir, pathways_c5, pathways_h) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  sc_subset <- subset(sc, Celltype..minor.lineage. == cell_type)
  seu_list <- SplitObject(sc_subset, split.by = "group")

  geneNMF_programs <- multiNMF(
    seu_list,
    assay = "RNA",
    slot = "data",
    k = params$k,
    L1 = c(0, 0),
    center = FALSE,
    nfeatures = params$nfeatures,
    seed = params$seed
  )

  geneNMF_metaprograms <- getMetaPrograms(
    geneNMF_programs,
    nMP = params$nMP,
    max.genes = params$max_genes,
    hclust.method = "ward.D2",
    min.confidence = params$min_confidence
  )

  saveRDS(geneNMF_programs, file.path(output_dir, "geneNMF_programs.rds"))
  saveRDS(geneNMF_metaprograms, file.path(output_dir, "geneNMF_metaprograms.rds"))

  mp_genes <- geneNMF_metaprograms$metaprograms.genes
  mp_weights <- geneNMF_metaprograms$metaprograms.genes.weights

  gene_df <- flatten_gene_list(mp_genes)
  weight_df <- flatten_weights(mp_weights)

  readr::write_tsv(gene_df, file.path(output_dir, "metaprograms_genes.tsv"))
  readr::write_tsv(weight_df, file.path(output_dir, "metaprograms_gene_weights.tsv"))

  gsea_c5 <- lapply(mp_genes, function(program) {
    run_ora(program_genes = program, universe_genes = rownames(sc_subset), pathways = pathways_c5)
  })
  gsea_h <- lapply(mp_genes, function(program) {
    run_ora(program_genes = program, universe_genes = rownames(sc_subset), pathways = pathways_h)
  })

  gsea_c5_df <- combine_gsea(gsea_c5, "C5_BP")
  gsea_h_df <- combine_gsea(gsea_h, "H")

  readr::write_tsv(gsea_c5_df, file.path(output_dir, "gsea_C5_BP.tsv"))
  readr::write_tsv(gsea_h_df, file.path(output_dir, "gsea_H.tsv"))

  top5 <- gsea_c5_df |>
    dplyr::group_by(MP) |>
    dplyr::slice_min(pval, n = 5, with_ties = FALSE) |>
    dplyr::ungroup()
  readr::write_tsv(top5, file.path(output_dir, "top5_pathways_C5_BP.tsv"))

  if (nrow(top5) > 0) {
    p <- ggplot(top5, aes(x = reorder(pathway, pval), y = -log10(pval), fill = MP)) +
      geom_col(show.legend = TRUE) +
      coord_flip() +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
      labs(x = "Pathway", y = "-log10(p-value)", title = "Top 5 Enriched Pathways per MP (C5 BP, ORA)") +
      scale_fill_brewer(palette = "Set3") +
      facet_wrap(~ MP, scales = "free_y")
    ggsave(file.path(output_dir, "top_pathways_barplot.pdf"), p, width = 9, height = 10)
    ggsave(file.path(output_dir, "top_pathways_barplot.png"), p, width = 9, height = 10, dpi = 300)
  }

  pdf(file.path(output_dir, "metaprogram_similarity_heatmap.pdf"), width = 7, height = 7)
  print(plotMetaPrograms(geneNMF_metaprograms, similarity.cutoff = c(0.1, 1)))
  dev.off()

  png(file.path(output_dir, "metaprogram_similarity_heatmap.png"), width = 1400, height = 1400, res = 200)
  print(plotMetaPrograms(geneNMF_metaprograms, similarity.cutoff = c(0.1, 1)))
  dev.off()

  apop_info <- pick_apoptosis_programs(gsea_c5_df, gsea_h_df)

  if (!is.null(apop_info$apop_summary) && nrow(apop_info$apop_summary) > 0) {
    apop_programs <- unique(apop_info$apop_summary$MP)
  } else {
    apop_programs <- character(0)
  }

  if (length(apop_programs) == 0 && nrow(gsea_h_df) > 0) {
    fallback <- gsea_h_df |>
      dplyr::group_by(MP) |>
      dplyr::slice_min(pval, n = 1, with_ties = FALSE) |>
      dplyr::ungroup()
    apop_programs <- fallback$MP[which.min(fallback$pval)]
  } else if (length(apop_programs) == 0 && nrow(gsea_c5_df) > 0) {
    fallback <- gsea_c5_df |>
      dplyr::group_by(MP) |>
      dplyr::slice_min(pval, n = 1, with_ties = FALSE) |>
      dplyr::ungroup()
    apop_programs <- fallback$MP[which.min(fallback$pval)]
  }

  apop_genes <- unique(unlist(mp_genes[apop_programs]))

  readr::write_tsv(
    tibble::tibble(program = apop_programs),
    file.path(output_dir, "apoptosis_programs.tsv")
  )
  readr::write_tsv(
    tibble::tibble(gene = apop_genes),
    file.path(output_dir, "apoptosis_program_genes.tsv")
  )

  pathway_lines <- c(
    paste0("Cell type: ", cell_type),
    paste0("NMF params: k=", paste(params$k, collapse = ","),
           ", nMP=", params$nMP,
           ", max.genes=", params$max_genes,
           ", nfeatures=", params$nfeatures,
           ", min.confidence=", params$min_confidence),
    "",
    "Top pathways per MP (C5 BP, ORA):"
  )

  for (mp in unique(top5$MP)) {
    mp_terms <- top5 |>
      dplyr::filter(MP == mp) |>
      dplyr::arrange(pval) |>
      dplyr::pull(pathway)
    pathway_lines <- c(pathway_lines, paste0(mp, ": ", paste(mp_terms, collapse = "; ")))
  }

  pathway_lines <- c(pathway_lines, "", "Apoptosis-related MPs (keyword-based):")
  if (!is.null(apop_info$apop_summary) && nrow(apop_info$apop_summary) > 0) {
    for (i in seq_len(nrow(apop_info$apop_summary))) {
      row <- apop_info$apop_summary[i, ]
      pathway_lines <- c(pathway_lines, paste0(row$MP, " -> ", row$pathway, " (p=", signif(row$pval, 3), ")"))
    }
  } else {
    pathway_lines <- c(pathway_lines, "No apoptosis keyword match found; used fallback MP with best overall enrichment.")
  }

  pathway_lines <- c(pathway_lines, "", paste0("Most relevant MP for apoptosis: ", apop_info$main_mp))
  safe_write_lines(file.path(output_dir, "program_pathways.txt"), pathway_lines)

  readme_lines <- c(
    "Outputs:",
    "- geneNMF_programs.rds: raw NMF programs per sample",
    "- geneNMF_metaprograms.rds: merged metaprograms (MPs)",
    "- metaprograms_genes.tsv: MP gene lists (ranked)",
    "- metaprograms_gene_weights.tsv: MP gene weights",
    "- gsea_C5_BP.tsv / gsea_H.tsv: enrichment results (ORA)",
    "- top5_pathways_C5_BP.tsv: top 5 GO BP pathways per MP",
    "- metaprogram_similarity_heatmap.pdf/png: MP similarity heatmap",
    "- top_pathways_barplot.pdf/png: top pathways barplot",
    "- apoptosis_programs.tsv: MPs flagged as apoptosis-related",
    "- apoptosis_program_genes.tsv: union gene set for apoptosis MPs",
    "",
    "Interpretation:",
    "- MPs are stable gene programs across samples.",
    "- Enrichment uses hypergeometric ORA with msigdbr gene sets.",
    "- Apoptosis-related MPs are detected by keyword matching on enriched pathways.",
    "- The most relevant MP is selected by the lowest apoptosis-related p-value.",
    "",
    paste0("Most relevant MP: ", apop_info$main_mp)
  )
  safe_write_lines(file.path(output_dir, "README.txt"), readme_lines)

  list(
    cell_type = cell_type,
    output_dir = output_dir,
    apop_programs = apop_programs,
    apop_genes = apop_genes,
    main_apop_mp = apop_info$main_mp
  )
}

message("Loading data: ", input_rds)
scRNA <- readRDS(input_rds)

message("Loading MSigDB gene sets via msigdbr")
msig_c5_bp <- msigdbr::msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP")
msig_h <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
pathways_c5 <- split(msig_c5_bp$gene_symbol, msig_c5_bp$gs_name)
pathways_h <- split(msig_h$gene_symbol, msig_h$gs_name)

results <- list()
for (ct in cell_types) {
  message("Running NMF for cell type: ", ct)
  out_dir <- file.path(output_root, paste0(ct, "_NMF"))
  results[[ct]] <- run_nmf_celltype(scRNA, ct, params, out_dir, pathways_c5, pathways_h)
}

apop_gene_sets <- lapply(results, function(x) x$apop_genes)
intersection_genes <- Reduce(intersect, apop_gene_sets)

intersection_dir <- file.path(output_root, "Intersection")
dir.create(intersection_dir, recursive = TRUE, showWarnings = FALSE)
readr::write_tsv(tibble::tibble(gene = intersection_genes), file.path(intersection_dir, "apoptosis_program_intersection_genes.tsv"))

summary_lines <- c(
  "Apoptosis program intersection summary",
  paste0("Cell types: ", paste(cell_types, collapse = ", ")),
  paste0("Intersection size: ", length(intersection_genes)),
  "",
  "Per cell type main apoptosis MP:",
  paste0(names(results), ": ", vapply(results, function(x) x$main_apop_mp, character(1)))
)

safe_write_lines(file.path(intersection_dir, "intersection_summary.txt"), summary_lines)

message("Done. Outputs in: ", output_root)
