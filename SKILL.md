---
name: nmf
description: Run Seurat plus GeneNMF metaprogram discovery and pathway enrichment for selected single-cell cell types from .h5ad, .rds, or .RData/.rda input. Use when the goal is stable MP identification and stable enrichment output, including per-MP gene lists as one-gene-per-line txt files.
---

# NMF Skill

## Overview

Run a single-stage workflow for:
1. Cell-type specific GeneNMF metaprogram discovery
2. Automatic `k_values` sweep with stability scoring and best-k selection
3. Per-MP gene export (TSV and one-gene-per-line TXT)
4. Per-MP enrichment (C5 BP and Hallmark ORA)
5. Stable outputs to support tuning of `k_values` and MP gene counts

This skill does not run cross-cell-type intersection logic.

## Required Inputs

- `input_path`: Input dataset path (`.rds`, `.RData/.rda`, or `.h5ad`).
- `celltype_col`: Metadata column used for cell type selection.
- `split_by`: Metadata column used to split samples for `multiNMF`.
- `cell_types`: Comma list or `auto`.
- `nmf_output_root`: Output root.
- `params_txt`: Parameter file, start from `references/nmf_params.txt`.

Optional:
- `rdata_object`: Object name when using `.RData/.rda`.
- `h5ad_matrix_source`: `X` or `raw`.
- `figure_output_root`: Separate figure directory.
- `clean_celltype_output`: Clean old outputs before each rerun (default `true`).
- `auto_select_k`: Automatically score each k candidate and choose best k.
- `skip_enrichment`: Skip enrichment if needed.
- `gmt_c5_bp`, `gmt_h`: GMT override files for enrichment.

## Runtime Environment Declaration

- Always run this skill in `runtime_env_prefix` from params.
- Default isolated env:
- `<skill_root>/_runtime/skill-envs/nmf`
- Do not run in base/global environments.

## Run Workflow

1. First use on a new machine/session: run commands in `references/firstnote.txt`.
   Define `SKILL_ROOT=/absolute/path/to/nmf` in WSL before using those commands.
2. Copy `references/nmf_params.txt` and edit values.
3. Run workflow:

```bash
bash scripts/run_full_nmf_workflow_in_env.sh --params <params_txt>
```

Equivalent single-stage command:

```bash
bash scripts/run_nmf_in_env.sh --params <params_txt>
```

`run_eachmp_in_env.sh` is deprecated and intentionally disabled.

## Workflow Behavior

1. Load object from `input_path`:
   - `.rds`: Seurat object (or SingleCellExperiment convertible to Seurat)
   - `.RData/.rda`: load Seurat object (or use `rdata_object`)
   - `.h5ad`: export matrix/metadata then rebuild Seurat object
2. For each configured cell type:
   - subset by `celltype_col`
   - split by `split_by`
   - sweep `k_values`, compute stability score for each k, select best k
   - run or reuse best-k NMF result
   - merge metaprograms via `getMetaPrograms`
3. Export per-MP genes and enrichment tables/figures.
   - Enrichment figures are generated per MP (no merged multi-MP figure).
4. Clean stale outputs for each cell type before writing fresh results (unless `clean_celltype_output=false`).
5. If any output is saved as `.h5ad`, always save a companion `.rds` with the same base name in the same folder.

## Main Outputs

- `nmf_output_root/<cell_type>_NMF/`
  - `k_stability_scores.tsv`
  - `selected_k.txt`
  - `selected_k_metaprogram_metrics.tsv`
  - `geneNMF_programs.rds`
  - `geneNMF_metaprograms.rds`
  - `metaprograms_genes.tsv`
  - `metaprograms_gene_weights.tsv`
  - `MP_genes_txt/<MP>.txt` (one gene per line)
  - `mp_gene_counts.tsv`
  - `enrichment_C5_BP.tsv`
  - `enrichment_H.tsv`
  - `enrichment_by_MP/C5_BP/<MP>.tsv`
  - `enrichment_by_MP/H/<MP>.tsv`
  - `enrichment_by_MP/C5_BP/<MP>_dotplot.pdf/png`
  - `enrichment_by_MP/C5_BP/<MP>_barplot.pdf/png`
  - `enrichment_by_MP/H/<MP>_dotplot.pdf/png`
  - `enrichment_by_MP/H/<MP>_barplot.pdf/png`
  - `top_terms_C5_BP.tsv`
  - `top_terms_H.tsv`
  - `metaprogram_similarity_heatmap.pdf/png`
  - `README.txt`
- Any `.h5ad` file in outputs must have a paired `.rds` file with the same base name in the same directory.
- `nmf_output_root/`
  - `run_summary.tsv`
  - `workflow_summary.txt`

## Parameters to Tune

Tune in `references/nmf_params.txt`:
- `k_values`
- `auto_select_k`
- `clean_celltype_output`
- `nMP`
- `max_genes`
- `min_confidence`
- `nfeatures`

These parameters jointly control best-k selection stability and per-MP gene counts.

## Resource Files

- `scripts/run_nmf_multi_param.R`: Main NMF + enrichment pipeline.
- `scripts/export_h5ad_to_mtx.py`: Export `.h5ad` matrix + metadata.
- `scripts/run_nmf_in_env.sh`: Execute main pipeline in isolated env.
- `scripts/run_full_nmf_workflow_in_env.sh`: Full workflow entrypoint.
- `scripts/run_each_mp_enrichment_param.R`: Deprecated compatibility script.
- `scripts/run_eachmp_in_env.sh`: Deprecated compatibility wrapper.
- `scripts/setup_linux_env.sh`: Build/update isolated env.
- `references/nmf_params.txt`: Parameter template.
- `references/environment-linux.yml`: Env spec.
- `references/firstnote.txt`: First-use checklist.


