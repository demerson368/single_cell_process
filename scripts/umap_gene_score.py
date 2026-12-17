#!/usr/bin/env python3
"""Simple UMAP colored by single-gene expression or a gene-list score.

Requires precomputed UMAP in adata.obsm['X_umap'].

Examples:
  python umap_gene_score.py --h5ad object.h5ad --gene Ptprc
  python umap_gene_score.py --h5ad object.h5ad --gene Ptprc --no-log
  python umap_gene_score.py --h5ad object.h5ad --gene-list genes.txt --out plot.png
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

PLOT_COL = "_umap_color"


def load_genes(path: Path) -> list[str]:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        genes = pd.read_excel(path).iloc[:, 0].dropna().astype(str).tolist()
    else:
        genes = path.read_text().splitlines()
    return [g.strip() for g in genes if g.strip()]


def find_gene(gene: str, var_names: pd.Index) -> str | None:
    candidates = [gene]
    if gene.isupper() and len(gene) > 1:
        candidates.append(gene[0] + gene[1:].lower())
    for name in candidates:
        if name in var_names:
            return name
    return None


def get_expression(adata: sc.AnnData, gene: str, layer: str | None, log: bool) -> np.ndarray:
    match = find_gene(gene, adata.var_names)
    if match is None:
        raise ValueError(f"Gene not found: {gene}")
    if layer is not None:
        x = adata[:, match].layers[layer]
    else:
        x = adata[:, match].X
    x = np.asarray(x.toarray() if hasattr(x, "toarray") else x).ravel()
    if log:
        x = np.log1p(x)
    return x


def score_gene_list(adata: sc.AnnData, genes: list[str], layer: str | None, log: bool) -> list[str]:
    present = []
    for gene in genes:
        match = find_gene(gene, adata.var_names)
        if match is not None and match not in present:
            present.append(match)
    if len(present) < 2:
        raise ValueError(f"Too few genes found in object ({len(present)}); need at least 2")
    sc.tl.score_genes(adata, gene_list=present, score_name=PLOT_COL, layer=layer, use_raw=False)
    if log:
        adata.obs[PLOT_COL] = np.log1p(adata.obs[PLOT_COL].astype(float))
    return present


def plot_umap(
    adata: sc.AnnData,
    outpath: Path,
    title: str,
    cmap: str,
    vmin: float | None,
    vmax: float | None,
) -> None:
    sc.pl.umap(
        adata,
        color=PLOT_COL,
        title=title,
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
        frameon=False,
        show=False,
    )
    plt.gcf().savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="UMAP colored by gene or gene-list score.")
    parser.add_argument("--h5ad", type=Path, required=True, help="Input .h5ad with X_umap")
    parser.add_argument("--out", type=Path, default=None, help="Output PNG (default: next to h5ad)")
    parser.add_argument("--layer", default=None, help="Expression layer (optional)")
    parser.add_argument("--title", default=None, help="Plot title")
    parser.add_argument("--cmap", default="inferno", help="Colormap (default: inferno)")
    parser.add_argument("--vmin", type=float, default=None, help="Color scale min")
    parser.add_argument("--vmax", type=float, default=None, help="Color scale max")
    parser.add_argument(
        "--log",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Apply log1p to gene expression or gene-list score (default: on)",
    )

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--gene", help="Single gene symbol")
    group.add_argument("--gene-list", type=Path, help="Gene list file (.txt or .xlsx)")
    return parser.parse_args()


def main() -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    sc.settings.set_figure_params(dpi=120, facecolor="white")

    args = parse_args()
    adata = sc.read_h5ad(args.h5ad)
    if "X_umap" not in adata.obsm:
        raise KeyError("Expected UMAP in adata.obsm['X_umap']")

    if args.gene is not None:
        match = find_gene(args.gene, adata.var_names)
        if match is None:
            raise ValueError(f"Gene not found: {args.gene}")
        adata.obs[PLOT_COL] = get_expression(adata, args.gene, args.layer, args.log)
        label = match
        log_suffix = " (log1p)" if args.log else ""
        title = args.title or f"{match} expression{log_suffix}"
        default_out = args.h5ad.parent / f"{args.h5ad.stem}_umap_{match}.png"
        print(f"Plotted expression for {match}{log_suffix}")
    else:
        genes = load_genes(args.gene_list)
        present = score_gene_list(adata, genes, args.layer, args.log)
        label = args.gene_list.stem
        log_suffix = " (log1p)" if args.log else ""
        title = args.title or f"Gene-set score ({len(present)} genes){log_suffix}"
        default_out = args.h5ad.parent / f"{args.h5ad.stem}_umap_{label}_score.png"
        print(f"Scored {len(present)} / {len(genes)} genes from {args.gene_list}{log_suffix}")

    values = adata.obs[PLOT_COL].astype(float)
    print(f"Range: {values.min():.4f} – {values.max():.4f} (median {values.median():.4f})")

    outpath = args.out or default_out
    outpath.parent.mkdir(parents=True, exist_ok=True)
    plot_umap(adata, outpath, title, args.cmap, args.vmin, args.vmax)
    print(f"Wrote {outpath}")


if __name__ == "__main__":
    main()
