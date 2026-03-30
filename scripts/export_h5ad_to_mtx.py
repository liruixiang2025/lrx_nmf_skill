#!/usr/bin/env python3
import argparse
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


def parse_args():
    p = argparse.ArgumentParser(description="Export h5ad matrix and metadata for Seurat reconstruction.")
    p.add_argument("--input", required=True, help="Input .h5ad path")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument(
        "--matrix-source",
        default="X",
        choices=["X", "raw"],
        help="Matrix source: X (default) or raw",
    )
    return p.parse_args()


def main():
    args = parse_args()
    in_path = Path(args.input).resolve()
    out_dir = Path(args.outdir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(str(in_path))

    if args.matrix_source == "raw":
        if adata.raw is None:
            raise ValueError("matrix-source=raw requested but adata.raw is None")
        x = adata.raw.X
        var_names = list(adata.raw.var_names)
    else:
        x = adata.X
        var_names = list(adata.var_names)

    if sparse.issparse(x):
        mat = x.tocsr()
    else:
        mat = sparse.csr_matrix(x)

    mmwrite(str(out_dir / "matrix.mtx"), mat)

    pd.DataFrame({"gene": var_names}).to_csv(
        out_dir / "genes.tsv", sep="\t", index=False, header=False
    )
    pd.DataFrame({"cell_id": list(adata.obs_names)}).to_csv(
        out_dir / "barcodes.tsv", sep="\t", index=False, header=False
    )

    obs = adata.obs.copy()
    obs.insert(0, "cell_id", obs.index.astype(str))
    obs.to_csv(out_dir / "obs.csv", index=False)

    with open(out_dir / "export_meta.txt", "w", encoding="utf-8") as f:
        f.write(f"input={in_path}\n")
        f.write(f"matrix_source={args.matrix_source}\n")
        f.write(f"n_cells={mat.shape[0]}\n")
        f.write(f"n_genes={mat.shape[1]}\n")

    print(f"[OK] Exported h5ad to: {out_dir}")


if __name__ == "__main__":
    main()
