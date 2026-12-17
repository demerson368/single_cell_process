#!/usr/bin/env python3
"""Filter integrated h5ad for cNMF (raw counts, optional stratified subsample).

cNMF requires no all-zero cells or genes. Use layers['counts'] when present.

Example:
  conda activate scrna45
  python scripts/prepare_cnmf_from_h5ad.py \\
    --h5ad /path/integrated_....h5ad \\
    --out-h5ad /path/cnmf_input_filtered.h5ad \\
    --max-cells 50000
"""

from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Prepare h5ad counts matrix for cNMF.")
    parser.add_argument("--h5ad", type=Path, required=True)
    parser.add_argument(
        "--out-h5ad",
        type=Path,
        default=None,
        help="Output path (default: <stem>_cnmf_filtered.h5ad beside input)",
    )
    parser.add_argument("--layer", default="counts", help="Counts layer (default: counts; fall back to X)")
    parser.add_argument(
        "--stratify-col",
        default="cell_type",
        help="obs column for stratified subsampling (default: cell_type)",
    )
    parser.add_argument(
        "--max-cells",
        type=int,
        default=None,
        help="Optional max cells (stratified by --stratify-col)",
    )
    parser.add_argument(
        "--summary-tsv",
        type=Path,
        default=None,
        help="Write one-row QC summary TSV (default: next to out-h5ad)",
    )
    parser.add_argument("--seed", type=int, default=14)
    return parser.parse_args()


def get_count_matrix(adata: ad.AnnData, layer: str) -> sp.spmatrix | np.ndarray:
    if layer in adata.layers:
        X = adata.layers[layer]
    else:
        if layer != "counts":
            raise KeyError(f"Layer '{layer}' missing; available: {list(adata.layers.keys())}")
        X = adata.X
    if sp.issparse(X):
        return X.tocsr()
    return np.asarray(X)


def filter_zero_sums(
    X: sp.spmatrix | np.ndarray,
    obs_names: pd.Index,
    var_names: pd.Index,
):
    if sp.issparse(X):
        cell_sums = np.asarray(X.sum(axis=1)).ravel()
        gene_sums = np.asarray(X.sum(axis=0)).ravel()
    else:
        cell_sums = X.sum(axis=1)
        gene_sums = X.sum(axis=0)

    keep_cells = cell_sums > 0
    keep_genes = gene_sums > 0
    if sp.issparse(X):
        X = X[keep_cells][:, keep_genes]
    else:
        X = X[np.ix_(keep_cells, keep_genes)]
    obs_names = obs_names[keep_cells]
    var_names = var_names[keep_genes]
    return (
        X,
        obs_names,
        var_names,
        int((~keep_cells).sum()),
        int((~keep_genes).sum()),
    )


def stratified_subsample(
    obs: pd.DataFrame,
    max_cells: int,
    stratify_col: str,
    seed: int,
) -> np.ndarray:
    if max_cells >= len(obs):
        return np.arange(len(obs), dtype=int)
    if stratify_col not in obs.columns:
        rng = np.random.default_rng(seed)
        return np.sort(rng.choice(len(obs), size=max_cells, replace=False))

    rng = np.random.default_rng(seed)
    groups = obs[stratify_col].astype(str)
    frac = max_cells / len(obs)
    picked: list[int] = []
    for _, idx in groups.groupby(groups, sort=False).groups.items():
        idx = np.asarray(list(idx))
        n_take = max(1, int(round(len(idx) * frac)))
        n_take = min(n_take, len(idx))
        picked.extend(rng.choice(idx, size=n_take, replace=False).tolist())

    if len(picked) > max_cells:
        picked = rng.choice(np.asarray(picked), size=max_cells, replace=False).tolist()
    elif len(picked) < max_cells:
        remaining = list(set(range(len(obs))) - set(picked))
        need = max_cells - len(picked)
        if remaining and need > 0:
            picked.extend(
                rng.choice(remaining, size=min(need, len(remaining)), replace=False).tolist()
            )
    return np.sort(np.asarray(picked, dtype=int))


def matrix_stats(X: sp.spmatrix | np.ndarray) -> dict[str, float]:
    if sp.issparse(X):
        nnz = X.nnz
        n_elem = X.shape[0] * X.shape[1]
        cell_sums = np.asarray(X.sum(axis=1)).ravel()
    else:
        nnz = int(np.count_nonzero(X))
        n_elem = X.size
        cell_sums = X.sum(axis=1)
    sparsity = 1.0 - (nnz / n_elem) if n_elem else 0.0
    return {
        "median_counts_per_cell": float(np.median(cell_sums)),
        "mean_counts_per_cell": float(np.mean(cell_sums)),
        "sparsity": float(sparsity),
    }


def main() -> None:
    args = parse_args()
    out_h5ad = args.out_h5ad or (args.h5ad.parent / f"{args.h5ad.stem}_cnmf_filtered.h5ad")
    summary_path = args.summary_tsv or out_h5ad.with_suffix(".qc.tsv")

    print(f"Reading {args.h5ad} (backed)")
    adata = ad.read_h5ad(args.h5ad, backed="r")
    obs = adata.obs.copy()
    var = adata.var.copy()
    X = get_count_matrix(adata, args.layer)
    adata.file.close()

    pick: np.ndarray | None = None
    if args.max_cells is not None:
        pick = stratified_subsample(obs, args.max_cells, args.stratify_col, args.seed)
        print(f"Subsampling {len(pick)} / {len(obs)} cells (stratify={args.stratify_col})")
        if sp.issparse(X):
            X = X[pick]
        else:
            X = X[pick]
        obs = obs.iloc[pick]

    X, obs_names, var_names, n_drop_cells, n_drop_genes = filter_zero_sums(
        X, obs.index, var.index
    )
    obs = obs.loc[obs_names]
    var = var.loc[var_names]

    if sp.issparse(X):
        if not np.issubdtype(X.dtype, np.integer):
            X = X.copy()
            X.data = np.rint(X.data).astype(np.int64)
    else:
        X = np.rint(X).astype(np.int64)

    print(f"Dropped {n_drop_cells} zero-sum cells, {n_drop_genes} zero-sum genes")
    print(f"Final shape: {X.shape[0]} cells x {X.shape[1]} genes")

    out = ad.AnnData(X=X, obs=obs, var=var)
    out.layers["counts"] = out.X.copy()
    out.uns["cnmf_prepare"] = {
        "source_h5ad": str(args.h5ad),
        "layer": args.layer,
        "max_cells": args.max_cells,
        "stratify_col": args.stratify_col,
        "seed": args.seed,
    }

    out.write_h5ad(out_h5ad)
    print(f"Wrote {out_h5ad}")

    stats = matrix_stats(X)
    row = {
        "h5ad_in": str(args.h5ad),
        "h5ad_out": str(out_h5ad),
        "n_obs": out.n_obs,
        "n_vars": out.n_vars,
        **stats,
    }
    pd.DataFrame([row]).to_csv(summary_path, sep="\t", index=False)
    print(f"Wrote {summary_path}")


if __name__ == "__main__":
    main()