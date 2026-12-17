#!/usr/bin/env python3
"""Allen cell-type UMAP with RELA-FUS1 and GFP reporter signature overlays.

Uses scanpy score_genes on a .h5ad object with Allen annotations in obs.

Also generates per-batch UMAP highlights where cells outside the focal batch
are drawn as a faded background.

Run with the scrna45 conda environment, e.g.:
  conda activate scrna45
  python umap_analysis_allen_fusion93.py --h5ad /path/to/object.h5ad
  python umap_analysis_allen_fusion93.py --h5ad ref.h5ad --umap-csv broad.umap_embeddings.csv
  # --h5ad only: use obsm['X_umap'] already stored in the file.
  # --umap-csv: match h5ad barcodes to the CSV and plot matched cells only.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.lines import Line2D

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from attach_umap_from_rds import attach_umap_from_csv

# Allen subclass colors from umap_analysis_allen_markers.R
SUBCLASS_COLS = {
    "IT-ET Glut": "#F21D1D",
    "NP-CT-L6b Glut": "#F23F1D",
    "OB-CR Glut": "#F2601D",
    "DG-IMN Glut": "#F2821D",
    "OB-IMN GABA": "#F2A41D",
    "CTX-CGE GABA": "#F2C51D",
    "CTX-MGE GABA": "#F2E71D",
    "CNU-MGE GABA": "#DCF21D",
    "CNU-LGE GABA": "#BAF21D",
    "CNU-HYa GABA": "#98F21D",
    "LSX GABA": "#77F21D",
    "HY GABA": "#55F21D",
    "CNU-HYa Glut": "#34F21D",
    "HY Glut": "#1DF228",
    "HY Gnrh1 Glut": "#1DF24A",
    "HY MM Glut": "#1DF26C",
    "MH-LH Glut": "#1DF28D",
    "TH Glut": "#1DF2AF",
    "MB Glut": "#1DF2D1",
    "MB GABA": "#1DF2F2",
    "MB Dopa": "#1DD1F2",
    "MB-HB Sero": "#AFAFAF",
    "P Glut": "#1D8DF2",
    "MY Glut": "#1D6CF2",
    "Pineal Glut": "#1D4AF2",
    "P GABA": "#1D28F2",
    "MY GABA": "#341DF2",
    "CB GABA": "#551DF2",
    "CB Glut": "#771DF2",
    "Astro-Epen": "#981DF2",
    "OPC-Oligo": "#BA1DF2",
    "OEC": "#BEBEBE", #ff7034
    "Vascular": "#964B00",
    "Microglia NN": "#F21DC5",
    "BAM NN": "#000000",
    "Monocytes NN": "#F21D82",
    "DC NN": "#F21D60",
    "Lymphoid NN": "#D2B48C",#"#F21D3F",
    "GABA": "#FFFF00",
    "Glut": "#34F21D",
}

GFP_GENES = [
    "Gfp",
    "GFP",
    "EGFP",
    "eGFP",
    "gfp",
    "egfp",
    "EGFP-L10a",
    "Gfp-L10a",
    "td-Tomato",
    "mCherry",
]

FUSION_SCORE_VMIN = 0.0
FUSION_SCORE_VMAX = 0.5
GFP_SCORE_VMIN = 0.0
GFP_SCORE_VMAX = 1.0


def human_to_mouse_gene(gene: str) -> str:
    if gene.isupper() and len(gene) > 1:
        return gene[0] + gene[1:].lower()
    return gene


def load_fusion_genes(path: Path) -> list[str]:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        txt_fallback = path.parent / "fusion93_genes.txt"
        try:
            genes = pd.read_excel(path).iloc[:, 0].dropna().astype(str).tolist()
        except ImportError:
            if txt_fallback.exists():
                genes = txt_fallback.read_text().splitlines()
            else:
                raise ImportError(
                    "Reading .xlsx requires openpyxl, or provide fusion93_genes.txt "
                    f"in {path.parent}"
                ) from None
    else:
        genes = path.read_text().splitlines()
    return [g.strip() for g in genes if g.strip()]


def map_gene_to_var(gene: str, var_names: pd.Index) -> str | None:
    candidates = []
    for candidate in (gene, human_to_mouse_gene(gene)):
        if candidate not in candidates:
            candidates.append(candidate)
    for candidate in candidates:
        if candidate in var_names:
            return candidate
    return None


def map_genes_to_var(genes: list[str], var_names: pd.Index) -> tuple[list[str], list[str]]:
    present: list[str] = []
    missing: list[str] = []
    seen: set[str] = set()
    for gene in genes:
        match = map_gene_to_var(gene, var_names)
        if match is not None and match not in seen:
            present.append(match)
            seen.add(match)
        elif match is None:
            missing.append(gene)
    return present, missing


def prepare_score_matrix(adata: sc.AnnData, layer: str | None) -> sc.AnnData:
    adata_score = adata.copy()
    if layer is not None:
        adata_score.X = adata_score.layers[layer].copy()
    if not np.issubdtype(adata_score.X.dtype, np.floating):
        sc.pp.normalize_total(adata_score, target_sum=1e4)
        sc.pp.log1p(adata_score)
    return adata_score


def score_gene_set(
    adata: sc.AnnData,
    gene_list: list[str],
    score_name: str,
    layer: str | None,
) -> None:
    adata_score = prepare_score_matrix(adata, layer)
    sc.tl.score_genes(
        adata_score,
        gene_list=gene_list,
        score_name=score_name,
        use_raw=False,
    )
    adata.obs[score_name] = adata_score.obs[score_name].astype(float)


def score_fusion_signature(
    adata: sc.AnnData,
    gene_list: list[str],
    score_name: str,
    layer: str | None,
) -> None:
    score_gene_set(adata, gene_list, score_name, layer)


def label_with_counts(obs: pd.Series) -> tuple[pd.Series, dict[str, str]]:
    counts = obs.value_counts()
    labels = [f"{name} (n={counts[name]})" for name in counts.index]
    mapping = {name: label for name, label in zip(counts.index, labels)}
    labeled = obs.map(mapping)
    return labeled.astype("category"), mapping


def summarize_by_celltype(
    adata: sc.AnnData,
    score_name: str,
    cell_type_col: str,
    high_mask: pd.Series,
) -> pd.DataFrame:
    df = adata.obs[[cell_type_col, score_name]].copy()
    df["high_scorer"] = high_mask.values
    summary = (
        df.groupby(cell_type_col, observed=True)
        .agg(
            n_cells=(score_name, "size"),
            mean_score=(score_name, "mean"),
            median_score=(score_name, "median"),
            max_score=(score_name, "max"),
            n_high_scorers=("high_scorer", "sum"),
        )
        .reset_index()
    )
    summary["pct_high_scorers"] = 100 * summary["n_high_scorers"] / summary["n_cells"]
    return summary.sort_values(["mean_score", "n_high_scorers"], ascending=False)


def top_scoring_cells(
    adata: sc.AnnData,
    score_name: str,
    cell_type_col: str,
    n_top: int,
) -> pd.DataFrame:
    cols = [cell_type_col, score_name, "UMAP_1", "UMAP_2"]
    optional = [c for c in ["batch", "orig.ident", "seurat_clusters"] if c in adata.obs.columns]
    out = adata.obs[cols + optional].copy()
    out.index.name = "cell_barcode"
    out = out.sort_values(score_name, ascending=False).head(n_top)
    return out.reset_index()


def build_labeled_palette(labels: pd.Series, base_palette: dict[str, str]) -> dict[str, str]:
    palette = {}
    for label in labels.astype(str).unique():
        base = label.rsplit(" (n=", 1)[0] if " (n=" in label else label
        palette[label] = base_palette.get(base, "#BBBBBB")
    return palette


def sanitize_filename(name: str) -> str:
    safe = "".join(ch if ch.isalnum() or ch in "-_" else "_" for ch in str(name))
    return safe.strip("_") or "batch"


def get_batch_values(adata: sc.AnnData, batch_col: str) -> list[str]:
    if batch_col not in adata.obs.columns:
        raise KeyError(f"Missing obs column: {batch_col}")
    return sorted(adata.obs[batch_col].astype(str).unique().tolist())


def _save_figure(fig: plt.Figure, outpath: Path) -> None:
    save_kwargs = {"dpi": 300, "bbox_inches": "tight"}
    try:
        fig.savefig(outpath, **save_kwargs, limitsize=False)
    except TypeError:
        fig.savefig(outpath, **save_kwargs)
    plt.close(fig)


def batch_celltype_legend_entries(
    adata: sc.AnnData,
    cell_type_col: str,
    batch_col: str,
    focal_batch: str,
    palette: dict[str, str],
) -> tuple[list[str], dict[str, str]]:
    batch_mask = adata.obs[batch_col].astype(str) == focal_batch
    counts = (
        adata.obs.loc[batch_mask, cell_type_col]
        .astype(str)
        .value_counts()
        .sort_values(ascending=False)
    )
    labels = [f"{name} (n={counts[name]})" for name in counts.index]
    colors = {
        label: palette.get(name, "#BBBBBB")
        for name, label in zip(counts.index, labels)
    }
    return labels, colors


def plot_celltype_legend(
    labels: list[str],
    palette: dict[str, str],
    outpath: Path,
    *,
    title: str = "cell_type",
) -> None:
    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=palette.get(label, "#BBBBBB"),
            markersize=4,
            label=label,
        )
        for label in labels
    ]
    height = max(8, 0.12 * len(labels))
    fig, ax = plt.subplots(figsize=(4, height))
    ax.legend(
        handles,
        labels,
        loc="center",
        frameon=False,
        fontsize=4,
        title=title,
        title_fontsize=6,
        markerscale=1,
        handletextpad=0.4,
        borderpad=0.2,
    )
    ax.axis("off")
    _save_figure(fig, outpath)


def _add_celltype_legend(
    ax: plt.Axes,
    labels: list[str],
    palette: dict[str, str],
    *,
    title: str = "cell_type",
) -> None:
    handles = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor=palette.get(label, "#BBBBBB"),
            markersize=4,
            label=label,
        )
        for label in labels
    ]
    ax.legend(
        handles,
        labels,
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        frameon=False,
        fontsize=4,
        title=title,
        title_fontsize=6,
        markerscale=1,
        handletextpad=0.4,
        borderpad=0.2,
    )


def plot_celltype_umap_batch_highlight(
    adata: sc.AnnData,
    cell_type_col: str,
    batch_col: str,
    focal_batch: str,
    palette: dict[str, str],
    outpath: Path,
    *,
    title: str | None = None,
    background_alpha: float = 0.08,
    point_size: float = 1.0,
    foreground_size: float = 2.0,
    legend_outpath: Path | None = None,
) -> None:
    umap = adata.obsm["X_umap"]
    batches = adata.obs[batch_col].astype(str)
    cell_types = adata.obs[cell_type_col].astype(str)
    bg_mask = (batches != focal_batch).to_numpy()
    fg_mask = (batches == focal_batch).to_numpy()
    legend_labels, legend_colors = batch_celltype_legend_entries(
        adata,
        cell_type_col,
        batch_col,
        focal_batch,
        palette,
    )

    fig, ax = plt.subplots(figsize=(12, 8))
    for cell_type in cell_types.unique():
        idx = bg_mask & (cell_types.to_numpy() == cell_type)
        if not idx.any():
            continue
        ax.scatter(
            umap[idx, 0],
            umap[idx, 1],
            c=palette.get(cell_type, "#CCCCCC"),
            s=point_size,
            alpha=background_alpha,
            linewidths=0,
            rasterized=True,
        )

    for cell_type in cell_types[fg_mask].unique():
        idx = fg_mask & (cell_types.to_numpy() == cell_type)
        if not idx.any():
            continue
        ax.scatter(
            umap[idx, 0],
            umap[idx, 1],
            c=palette.get(cell_type, "#BBBBBB"),
            s=foreground_size,
            alpha=0.95,
            linewidths=0,
            rasterized=True,
        )

    if legend_labels:
        _add_celltype_legend(
            ax,
            legend_labels,
            legend_colors,
            title=f"cell_type ({focal_batch})",
        )
        fig.subplots_adjust(right=0.72)

    ax.set_title(title or f"Cell types — batch {focal_batch}")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    _save_figure(fig, outpath)

    if legend_outpath is not None and legend_labels:
        plot_celltype_legend(
            legend_labels,
            legend_colors,
            legend_outpath,
            title=f"cell_type ({focal_batch})",
        )


def plot_score_umap_batch_highlight(
    adata: sc.AnnData,
    score_name: str,
    batch_col: str,
    focal_batch: str,
    outpath: Path,
    *,
    title: str | None = None,
    cmap: str = "inferno",
    vmin: float | None = None,
    vmax: float | None = None,
    background_alpha: float = 0.08,
    background_color: str = "#D0D0D0",
    point_size: float = 1.0,
    foreground_size: float = 3.0,
) -> None:
    umap = adata.obsm["X_umap"]
    batches = adata.obs[batch_col].astype(str)
    scores = adata.obs[score_name].to_numpy()
    bg_mask = (batches != focal_batch).to_numpy()
    fg_mask = (batches == focal_batch).to_numpy()
    color_vmin = vmin if vmin is not None else float(np.min(scores))
    color_vmax = vmax if vmax is not None else float(np.max(scores))

    fig, ax = plt.subplots(figsize=(10, 8))
    if bg_mask.any():
        ax.scatter(
            umap[bg_mask, 0],
            umap[bg_mask, 1],
            c=background_color,
            s=point_size,
            alpha=background_alpha,
            linewidths=0,
            rasterized=True,
        )

    if fg_mask.any():
        sc_plot = ax.scatter(
            umap[fg_mask, 0],
            umap[fg_mask, 1],
            c=scores[fg_mask],
            cmap=cmap,
            s=foreground_size,
            alpha=0.95,
            linewidths=0,
            rasterized=True,
            vmin=color_vmin,
            vmax=color_vmax,
        )
        fig.colorbar(sc_plot, ax=ax, label=score_name, shrink=0.8)

    ax.set_title(title or f"{score_name} — batch {focal_batch}")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    _save_figure(fig, outpath)


def plot_celltype_umap(
    adata: sc.AnnData,
    cell_type_col: str,
    label_col: str,
    palette: dict[str, str],
    outpath: Path,
) -> None:
    color_map = build_labeled_palette(adata.obs[label_col], palette)
    adata.uns.pop(f"{label_col}_colors", None)
    sc.pl.umap(
        adata,
        color=label_col,
        palette=color_map,
        title="",#"Allen cell types",
        legend_loc="right margin",
        legend_fontsize=6,
        frameon=False,
        show=False,
    )
    plt.gcf().savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close()


def plot_score_umap(
    adata: sc.AnnData,
    score_name: str,
    outpath: Path,
    title: str,
    cmap: str = "inferno",
    vmin: float | None = None,
    vmax: float | None = None,
) -> None:
    sc.pl.umap(
        adata,
        color=score_name,
        cmap=cmap,
        title=title,
        vmin=vmin,
        vmax=vmax,
        frameon=False,
        show=False,
    )
    plt.gcf().savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close()


def plot_overlay_umap(
    adata: sc.AnnData,
    cell_type_col: str,
    score_name: str,
    high_mask: pd.Series,
    palette: dict[str, str],
    outpath: Path,
    cmap: str = "inferno",
    vmin: float | None = None,
    vmax: float | None = None,
    title: str | None = None,
) -> None:
    umap = adata.obsm["X_umap"]
    groups = adata.obs[cell_type_col].astype(str)
    scores = adata.obs[score_name].to_numpy()
    color_vmin = vmin if vmin is not None else (scores[high_mask].min() if high_mask.any() else scores.min())
    color_vmax = vmax if vmax is not None else scores.max()

    fig, ax = plt.subplots(figsize=(10, 8))
    for cell_type in groups.unique():
        idx = (groups == cell_type).to_numpy() & (~high_mask.to_numpy())
        if not idx.any():
            continue
        ax.scatter(
            umap[idx, 0],
            umap[idx, 1],
            c=palette.get(cell_type, "#CCCCCC"),
            s=1,
            alpha=0.12,
            linewidths=0,
            rasterized=True,
        )

    high_idx = high_mask.to_numpy()
    if high_idx.any():
        sc_plot = ax.scatter(
            umap[high_idx, 0],
            umap[high_idx, 1],
            c=scores[high_idx],
            cmap=cmap,
            s=4,
            alpha=0.95,
            linewidths=0,
            rasterized=True,
            vmin=color_vmin,
            vmax=color_vmax,
        )
        fig.colorbar(sc_plot, ax=ax, label=score_name, shrink=0.8)

    for cell_type in groups.unique():
        idx = (groups == cell_type).to_numpy()
        ax.text(
            umap[idx, 0].mean(),
            umap[idx, 1].mean(),
            cell_type,
            fontsize=6,
            ha="center",
            va="center",
            color="black",
            bbox={"facecolor": "white", "alpha": 0.6, "edgecolor": "none", "pad": 0.2},
        )

    ax.set_title(title or f"Allen cell types with high {score_name} scorers")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


def run_batch_highlight_plots(
    adata: sc.AnnData,
    args: argparse.Namespace,
    prefix: str,
    outdir: Path,
    palette: dict[str, str],
    *,
    celltype_prefix: str,
    celltype_title: str,
) -> None:
    if args.skip_batch_plots:
        print("Skipping per-batch UMAP highlights (--skip-batch-plots)")
        return
    if args.batch_col not in adata.obs.columns:
        print(f"Skipping per-batch UMAP highlights: missing obs column '{args.batch_col}'")
        return

    batches = get_batch_values(adata, args.batch_col)
    print(f"Generating per-batch UMAP highlights for {len(batches)} batches in '{args.batch_col}'")

    for batch in batches:
        batch_slug = sanitize_filename(batch)
        plot_celltype_umap_batch_highlight(
            adata,
            args.cell_type_col,
            args.batch_col,
            batch,
            palette,
            outdir / f"{prefix}_umap_{celltype_prefix}_celltype_batch_{batch_slug}.png",
            #title=f"{celltype_title} — batch {batch}",
            background_alpha=args.batch_background_alpha,
            legend_outpath=outdir / f"{prefix}_umap_{celltype_prefix}_celltype_batch_{batch_slug}_legend.png",
        )
        plot_score_umap_batch_highlight(
            adata,
            args.score_name,
            args.batch_col,
            batch,
            outdir / f"{prefix}_umap_fusion93_score_batch_{batch_slug}.png",
            title=f"RELA-FUS1 93-gene signature score — batch {batch}",
            vmin=args.fusion_score_vmin,
            vmax=args.fusion_score_vmax,
            background_alpha=args.batch_background_alpha,
        )

    if args.gfp_score_name in adata.obs.columns:
        for batch in batches:
            batch_slug = sanitize_filename(batch)
            plot_score_umap_batch_highlight(
                adata,
                args.gfp_score_name,
                args.batch_col,
                batch,
                outdir / f"{prefix}_umap_gfp_score_batch_{batch_slug}.png",
                title=f"GFP reporter score — batch {batch}",
                cmap="Greens",
                vmin=args.gfp_score_vmin,
                vmax=args.gfp_score_vmax,
                background_alpha=args.batch_background_alpha,
            )

    print(f"Wrote per-batch UMAP highlights to {outdir}")


def parse_args() -> argparse.Namespace:
    project_dir = Path("/research/groups/mackgrp/home/demerson/single_cell_process")
    default_dir = Path(
        "/Volumes/groups/mackgrp/home/common/Analysis/seqData.Tuyu/"
        "RABV_scRNAseq_202507/Dan_Emerson_analysis/merged_dJ33_J51_D87_J58_J59_J61_D85_J52_J53/"
    )
    default_h5ad = (
        default_dir
        / "integrated_dJ33_J51_D87_J58_J59_J61_D85_J52_J53_ambient_corrected_v2_mito_doublet_removal_SCT_update.h5ad"
    )
    default_gene_list = (
        project_dir
        / "ependymoma_reference/93_core_gene_set_commonly_upregulated_in_human_and_mouse_C11orf95_RELAFUS1_driven_ependymoma.xlsx"
    )

    parser = argparse.ArgumentParser(
        description="Allen cell-type UMAP with RELA-FUS1 fusion gene signature overlay."
    )
    parser.add_argument("--h5ad", type=Path, default=default_h5ad, help="Input .h5ad object")
    parser.add_argument(
        "--umap-rds",
        type=Path,
        default=None,
        help="Seurat .rds to copy umap embeddings from when h5ad lacks X_umap",
    )
    parser.add_argument(
        "--umap-from-h5ad",
        type=Path,
        default=None,
        help="Integrated h5ad with obsm X_umap (same barcodes as plot h5ad)",
    )
    parser.add_argument(
        "--umap-csv",
        type=Path,
        default=None,
        help=(
            "Optional UMAP embeddings CSV (index = cell barcode, columns UMAP1/UMAP2). "
            "When set, match h5ad barcodes to the CSV and keep only matched cells."
        ),
    )
    parser.add_argument("--gene-list", type=Path, default=default_gene_list, help="Fusion gene list (.xlsx or .txt)")
    parser.add_argument("--outdir", type=Path, default=None, help="Output directory (defaults to h5ad directory)")
    parser.add_argument("--cell-type-col", default="cell_type", help="Allen annotation column in adata.obs")
    parser.add_argument("--score-name", default="fusion93_score", help="Column name for fusion score_genes output")
    parser.add_argument("--gfp-score-name", default="gfp_score", help="Column name for GFP score_genes output")
    parser.add_argument(
        "--gfp-genes",
        nargs="+",
        default=GFP_GENES,
        help="Reporter genes to use for GFP scoring",
    )
    parser.add_argument("--layer", default=None, help="Expression layer to score (defaults to X with log-normalization if needed)")
    parser.add_argument(
        "--high-quantile",
        type=float,
        default=0.9,
        help="Quantile threshold for defining high-scoring cells (default: 0.9)",
    )
    parser.add_argument(
        "--fusion-score-vmin",
        type=float,
        default=FUSION_SCORE_VMIN,
        help="Color scale minimum for fusion score UMAPs (default: 0)",
    )
    parser.add_argument(
        "--fusion-score-vmax",
        type=float,
        default=FUSION_SCORE_VMAX,
        help="Color scale maximum for fusion score UMAPs (default: 0.5)",
    )
    parser.add_argument(
        "--gfp-score-vmin",
        type=float,
        default=GFP_SCORE_VMIN,
        help="Color scale minimum for GFP score UMAPs (default: 0)",
    )
    parser.add_argument(
        "--gfp-score-vmax",
        type=float,
        default=GFP_SCORE_VMAX,
        help="Color scale maximum for GFP score UMAPs (default: 1)",
    )
    parser.add_argument("--top-n", type=int, default=500, help="Number of top-scoring cells to export")
    parser.add_argument("--prefix", default=None, help="Output filename prefix (defaults to h5ad stem)")
    parser.add_argument("--batch-col", default="batch", help="Batch column in adata.obs for per-batch UMAP highlights")
    parser.add_argument(
        "--batch-background-alpha",
        type=float,
        default=0.08,
        help="Alpha for cells outside the highlighted batch (default: 0.08)",
    )
    parser.add_argument(
        "--skip-batch-plots",
        action="store_true",
        help="Skip per-batch highlighted UMAP plots",
    )
    return parser.parse_args()


def main() -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba_cache")
    if hasattr(sc, "set_figure_params"):
        sc.set_figure_params(dpi=120, facecolor="white")
    else:
        sc.settings.set_figure_params(dpi=120, facecolor="white")

    args = parse_args()
    outdir = args.outdir or args.h5ad.parent
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or args.h5ad.stem

    print(f"Loading {args.h5ad}")
    adata = sc.read_h5ad(args.h5ad)
    if args.umap_csv is not None:
        print(f"Attaching UMAP from CSV (inner join h5ad barcodes to CSV): {args.umap_csv}")
        adata = attach_umap_from_csv(adata, args.umap_csv, inner_join=True)
    elif "X_umap" not in adata.obsm:
        if args.umap_rds is not None or args.umap_from_h5ad is not None:
            from attach_umap_from_rds import attach_umap_from_h5ad, attach_umap_from_rds

            if args.umap_from_h5ad is not None:
                adata = attach_umap_from_h5ad(adata, args.umap_from_h5ad, inner_join=True)
            else:
                adata = attach_umap_from_rds(adata, args.umap_rds, inner_join=True)
        else:
            raise KeyError(
                "No adata.obsm['X_umap']. Pass --h5ad with embedded UMAP coordinates, "
                "or pass --umap-csv to attach coordinates for matching barcodes only."
            )
    else:
        print(f"Using UMAP already in h5ad: adata.obsm['X_umap'] ({adata.n_obs} cells)")
    if args.cell_type_col not in adata.obs.columns:
        raise KeyError(f"Missing obs column: {args.cell_type_col}")

    fusion_genes = load_fusion_genes(args.gene_list)
    present_genes, missing_genes = map_genes_to_var(fusion_genes, adata.var_names)
    print(f"Fusion gene list: {len(fusion_genes)} genes, {len(present_genes)} found in object")
    if missing_genes:
        print(f"Missing genes ({len(missing_genes)}): {', '.join(missing_genes[:10])}" + (" ..." if len(missing_genes) > 10 else ""))
    if len(present_genes) < 5:
        raise ValueError("Too few fusion genes found in the object to score reliably")

    score_fusion_signature(adata, present_genes, args.score_name, args.layer)
    high_threshold = float(np.quantile(adata.obs[args.score_name], args.high_quantile))
    high_mask = adata.obs[args.score_name] >= high_threshold
    print(f"High-score threshold (q={args.high_quantile}): {high_threshold:.4f} ({high_mask.sum()} cells)")

    labeled_types, _ = label_with_counts(adata.obs[args.cell_type_col].astype(str))
    adata.obs[f"{args.cell_type_col}_n"] = labeled_types

    summary = summarize_by_celltype(adata, args.score_name, args.cell_type_col, high_mask)
    summary_path = outdir / f"{prefix}_fusion93_score_by_celltype.csv"
    summary.to_csv(summary_path, index=False)

    top_cells = top_scoring_cells(adata, args.score_name, args.cell_type_col, args.top_n)
    top_cells_path = outdir / f"{prefix}_fusion93_top_scoring_cells.csv"
    top_cells.to_csv(top_cells_path, index=False)

    plot_celltype_umap(
        adata,
        args.cell_type_col,
        f"{args.cell_type_col}_n",
        SUBCLASS_COLS,
        outdir / f"{prefix}_umap_allen_celltype.png",
    )
    plot_score_umap(
        adata,
        args.score_name,
        outdir / f"{prefix}_umap_fusion93_score.png",
        title="RELA-FUS1 93-gene signature score",
        vmin=args.fusion_score_vmin,
        vmax=args.fusion_score_vmax,
    )
    plot_overlay_umap(
        adata,
        args.cell_type_col,
        args.score_name,
        high_mask,
        SUBCLASS_COLS,
        outdir / f"{prefix}_umap_fusion93_overlay.png",
        vmin=args.fusion_score_vmin,
        vmax=args.fusion_score_vmax,
    )

    gfp_genes_present, gfp_genes_missing = map_genes_to_var(args.gfp_genes, adata.var_names)
    print(f"GFP gene list: {len(args.gfp_genes)} candidates, {len(gfp_genes_present)} found in object")
    if gfp_genes_present:
        print(f"GFP genes used for scoring: {', '.join(gfp_genes_present)}")
    if gfp_genes_missing:
        print(
            f"GFP genes not found ({len(gfp_genes_missing)}): "
            f"{', '.join(gfp_genes_missing)}"
        )
    if len(gfp_genes_present) == 0:
        print("Skipping GFP UMAP: no GFP reporter genes found in object")
    else:
        score_gene_set(adata, gfp_genes_present, args.gfp_score_name, args.layer)
        gfp_high_threshold = float(np.quantile(adata.obs[args.gfp_score_name], args.high_quantile))
        gfp_high_mask = adata.obs[args.gfp_score_name] >= gfp_high_threshold
        print(
            f"GFP high-score threshold (q={args.high_quantile}): "
            f"{gfp_high_threshold:.4f} ({gfp_high_mask.sum()} cells)"
        )

        gfp_summary = summarize_by_celltype(
            adata, args.gfp_score_name, args.cell_type_col, gfp_high_mask
        )
        gfp_summary_path = outdir / f"{prefix}_gfp_score_by_celltype.csv"
        gfp_summary.to_csv(gfp_summary_path, index=False)

        gfp_top_cells = top_scoring_cells(
            adata, args.gfp_score_name, args.cell_type_col, args.top_n
        )
        gfp_top_cells_path = outdir / f"{prefix}_gfp_top_scoring_cells.csv"
        gfp_top_cells.to_csv(gfp_top_cells_path, index=False)

        plot_score_umap(
            adata,
            args.gfp_score_name,
            outdir / f"{prefix}_umap_gfp_score.png",
            title="GFP reporter score",
            cmap="Greens",
            vmin=args.gfp_score_vmin,
            vmax=args.gfp_score_vmax,
        )
        plot_overlay_umap(
            adata,
            args.cell_type_col,
            args.gfp_score_name,
            gfp_high_mask,
            SUBCLASS_COLS,
            outdir / f"{prefix}_umap_gfp_overlay.png",
            cmap="Greens",
            vmin=args.gfp_score_vmin,
            vmax=args.gfp_score_vmax,
        )

        print(f"Wrote GFP summary: {gfp_summary_path}")
        print(f"Wrote GFP top cells: {gfp_top_cells_path}")
        print("Top cell types by mean GFP score:")
        print(
            gfp_summary[[args.cell_type_col, "mean_score", "n_high_scorers", "pct_high_scorers"]]
            .head(10)
            .to_string(index=False)
        )

    run_batch_highlight_plots(
        adata,
        args,
        prefix,
        outdir,
        SUBCLASS_COLS,
        celltype_prefix="allen",
        celltype_title="",#"Allen cell types",
    )

    print(f"Wrote summary: {summary_path}")
    print(f"Wrote top cells: {top_cells_path}")
    print("Top cell types by mean fusion score:")
    print(summary[[args.cell_type_col, "mean_score", "n_high_scorers", "pct_high_scorers"]].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
