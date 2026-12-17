#!/usr/bin/env python3
"""mm.brain.v2 cell-type UMAP with RELA-FUS1 and GFP reporter signature overlays.

Built from umap_analysis_mmv2_markers.R plus fusion/GFP scoring from
umap_analysis_allen_fusion93.py.

Also generates per-batch UMAP highlights where cells outside the focal batch
are drawn as a faded background.

Run with the scrna45 conda environment, e.g.:
  conda activate scrna45
  python umap_analysis_mmv2_fusion93.py --h5ad /path/to/object.h5ad
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import umap_analysis_allen_fusion93 as common

MMV2_PALETTE_ANCHORS = [
    "#F21D1D", "#F23F1D", "#F2601D", "#F2821D", "#F2A41D", "#F2C51D",
    "#F2E71D", "#DCF21D", "#BAF21D", "#98F21D", "#77F21D", "#55F21D",
    "#34F21D", "#1DF228", "#1DF24A", "#1DF26C", "#1DF28D", "#1DF2AF",
    "#1DF2D1", "#1DF2F2", "#1DD1F2", "#1DAFF2", "#1D8DF2", "#1D6CF2",
    "#1D4AF2", "#1D28F2", "#341DF2", "#551DF2", "#771DF2", "#981DF2",
    "#BA1DF2", "#DC1DF2", "#F21DE7", "#F21DC5", "#F21DA4", "#F21D82",
    "#F21D60", "#F21D3F",
]


def load_mmv2_cell_names(mmv2_file: Path) -> list[str]:
    txt_fallbacks = [
        mmv2_file.parent / "mmv2_cell_names.txt",
        SCRIPT_DIR / "mmv2_cell_names.txt",
    ]
    try:
        reference = pd.read_excel(mmv2_file, sheet_name="Sheet1")
        return reference["cellName"].dropna().astype(str).unique().tolist()
    except ImportError:
        for txt_path in txt_fallbacks:
            if txt_path.exists():
                names = [line.strip() for line in txt_path.read_text().splitlines() if line.strip()]
                if names:
                    print(f"Loaded mm.brain.v2 cell names from fallback: {txt_path}")
                    return names
        raise ImportError(
            "Reading mm.brain.v2.xlsx requires openpyxl, or provide mmv2_cell_names.txt "
            f"in {mmv2_file.parent} or {SCRIPT_DIR}"
        ) from None


def build_mmv2_palette(cell_names: list[str]) -> dict[str, str]:
    cmap = mcolors.LinearSegmentedColormap.from_list(
        "mmv2",
        MMV2_PALETTE_ANCHORS,
        N=max(len(cell_names), 2),
    )
    if len(cell_names) == 1:
        return {cell_names[0]: mcolors.to_hex(cmap(0.0))}
    hex_colors = [
        mcolors.to_hex(cmap(i / (len(cell_names) - 1)))
        for i in range(len(cell_names))
    ]
    return dict(zip(cell_names, hex_colors))


def make_labeled_palette(
    obs: pd.Series,
    base_palette: dict[str, str],
) -> tuple[list[str], dict[str, str]]:
    counts = obs.astype(str).value_counts().sort_values(ascending=False)
    labels = [f"{name} (n={counts[name]})" for name in counts.index]
    colors = {
        label: base_palette.get(name, "#BBBBBB")
        for name, label in zip(counts.index, labels)
    }
    return labels, colors


def plot_celltype_umap(
    adata: sc.AnnData,
    label_col: str,
    palette: dict[str, str],
    outpath: Path,
) -> None:
    color_map = common.build_labeled_palette(adata.obs[label_col], palette)
    adata.uns.pop(f"{label_col}_colors", None)
    sc.pl.umap(
        adata,
        color=label_col,
        palette=color_map,
        title="mm.brain.v2 cell types",
        legend_loc=None,
        frameon=False,
        show=False,
    )
    plt.gcf().savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close()


def plot_celltype_legend(
    labels: list[str],
    palette: dict[str, str],
    outpath: Path,
) -> None:
    common.plot_celltype_legend(labels, palette, outpath)


def run_batch_highlight_plots(
    adata: sc.AnnData,
    args: argparse.Namespace,
    prefix: str,
    outdir: Path,
    mmv2_palette: dict[str, str],
) -> None:
    if args.skip_batch_plots:
        print("Skipping per-batch UMAP highlights (--skip-batch-plots)")
        return
    if args.batch_col not in adata.obs.columns:
        print(f"Skipping per-batch UMAP highlights: missing obs column '{args.batch_col}'")
        return

    batches = common.get_batch_values(adata, args.batch_col)
    print(f"Generating per-batch UMAP highlights for {len(batches)} batches in '{args.batch_col}'")

    for batch in batches:
        batch_slug = common.sanitize_filename(batch)
        common.plot_celltype_umap_batch_highlight(
            adata,
            args.cell_type_col,
            args.batch_col,
            batch,
            mmv2_palette,
            outdir / f"{prefix}_umap_mmv2_celltype_batch_{batch_slug}.png",
            title=f"mm.brain.v2 cell types — batch {batch}",
            background_alpha=args.batch_background_alpha,
            legend_outpath=outdir / f"{prefix}_umap_mmv2_celltype_batch_{batch_slug}_legend.png",
        )
        common.plot_score_umap_batch_highlight(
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
            batch_slug = common.sanitize_filename(batch)
            common.plot_score_umap_batch_highlight(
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
        "RABV_scRNAseq_202507/Dan_Emerson_analysis/merged_comprehensive_v1/"
    )
    default_h5ad = default_dir / "integrated_comprehensive_v1_mmv2_ref_rawcounts_with_labels.h5ad"
    default_gene_list = (
        project_dir
        / "ependymoma_reference/93_core_gene_set_commonly_upregulated_in_human_and_mouse_C11orf95_RELAFUS1_driven_ependymoma.xlsx"
    )
    default_mmv2_ref = Path(
        "/research/groups/mackgrp/home/demerson/CellTypeEstimate/db/mm.brain.v2.xlsx"
    )

    parser = argparse.ArgumentParser(
        description="mm.brain.v2 cell-type UMAP with RELA-FUS1 and GFP signature overlays."
    )
    parser.add_argument("--h5ad", type=Path, default=default_h5ad, help="Input .h5ad object")
    parser.add_argument("--mmv2-ref", type=Path, default=default_mmv2_ref, help="mm.brain.v2.xlsx reference")
    parser.add_argument("--gene-list", type=Path, default=default_gene_list, help="Fusion gene list (.xlsx or .txt)")
    parser.add_argument("--outdir", type=Path, default=None, help="Output directory (defaults to h5ad directory)")
    parser.add_argument("--cell-type-col", default="cell_type", help="Cell-type annotation column in adata.obs")
    parser.add_argument("--score-name", default="fusion93_score", help="Column name for fusion score_genes output")
    parser.add_argument("--gfp-score-name", default="gfp_score", help="Column name for GFP score_genes output")
    parser.add_argument(
        "--gfp-genes",
        nargs="+",
        default=common.GFP_GENES,
        help="Reporter genes to use for GFP scoring",
    )
    parser.add_argument("--layer", default=None, help="Expression layer to score")
    parser.add_argument("--high-quantile", type=float, default=0.9, help="High-scorer quantile threshold")
    parser.add_argument("--fusion-score-vmin", type=float, default=common.FUSION_SCORE_VMIN)
    parser.add_argument("--fusion-score-vmax", type=float, default=common.FUSION_SCORE_VMAX)
    parser.add_argument("--gfp-score-vmin", type=float, default=common.GFP_SCORE_VMIN)
    parser.add_argument("--gfp-score-vmax", type=float, default=common.GFP_SCORE_VMAX)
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


def run_signature_analysis(
    adata: sc.AnnData,
    args: argparse.Namespace,
    prefix: str,
    outdir: Path,
    mmv2_palette: dict[str, str],
) -> None:
    label_col = f"{args.cell_type_col}_n"
    labeled_types, _ = common.label_with_counts(adata.obs[args.cell_type_col].astype(str))
    adata.obs[label_col] = labeled_types
    legend_labels, legend_colors = make_labeled_palette(
        adata.obs[args.cell_type_col].astype(str),
        mmv2_palette,
    )

    plot_celltype_umap(
        adata,
        label_col,
        mmv2_palette,
        outdir / f"{prefix}_umap_mmv2_celltype.png",
    )
    plot_celltype_legend(
        legend_labels,
        legend_colors,
        outdir / f"{prefix}_umap_mmv2_celltype_legend.png",
    )

    fusion_genes = common.load_fusion_genes(args.gene_list)
    present_genes, missing_genes = common.map_genes_to_var(fusion_genes, adata.var_names)
    print(f"Fusion gene list: {len(fusion_genes)} genes, {len(present_genes)} found in object")
    if missing_genes:
        print(
            f"Missing genes ({len(missing_genes)}): "
            f"{', '.join(missing_genes[:10])}"
            + (" ..." if len(missing_genes) > 10 else "")
        )
    if len(present_genes) < 5:
        raise ValueError("Too few fusion genes found in the object to score reliably")

    common.score_gene_set(adata, present_genes, args.score_name, args.layer)
    high_threshold = float(np.quantile(adata.obs[args.score_name], args.high_quantile))
    high_mask = adata.obs[args.score_name] >= high_threshold
    print(f"Fusion high-score threshold (q={args.high_quantile}): {high_threshold:.4f} ({high_mask.sum()} cells)")

    summary = common.summarize_by_celltype(adata, args.score_name, args.cell_type_col, high_mask)
    summary_path = outdir / f"{prefix}_fusion93_score_by_celltype.csv"
    summary.to_csv(summary_path, index=False)

    top_cells = common.top_scoring_cells(adata, args.score_name, args.cell_type_col, args.top_n)
    top_cells_path = outdir / f"{prefix}_fusion93_top_scoring_cells.csv"
    top_cells.to_csv(top_cells_path, index=False)

    common.plot_score_umap(
        adata,
        args.score_name,
        outdir / f"{prefix}_umap_fusion93_score.png",
        title="RELA-FUS1 93-gene signature score",
        vmin=args.fusion_score_vmin,
        vmax=args.fusion_score_vmax,
    )
    common.plot_overlay_umap(
        adata,
        args.cell_type_col,
        args.score_name,
        high_mask,
        mmv2_palette,
        outdir / f"{prefix}_umap_fusion93_overlay.png",
        vmin=args.fusion_score_vmin,
        vmax=args.fusion_score_vmax,
        title=f"mm.brain.v2 cell types with high {args.score_name} scorers",
    )

    gfp_genes_present, gfp_genes_missing = common.map_genes_to_var(args.gfp_genes, adata.var_names)
    print(f"GFP gene list: {len(args.gfp_genes)} candidates, {len(gfp_genes_present)} found in object")
    if gfp_genes_present:
        print(f"GFP genes used for scoring: {', '.join(gfp_genes_present)}")
    if gfp_genes_missing:
        print(f"GFP genes not found ({len(gfp_genes_missing)}): {', '.join(gfp_genes_missing)}")

    if len(gfp_genes_present) == 0:
        print("Skipping GFP UMAP: no GFP reporter genes found in object")
    else:
        common.score_gene_set(adata, gfp_genes_present, args.gfp_score_name, args.layer)
        gfp_high_threshold = float(np.quantile(adata.obs[args.gfp_score_name], args.high_quantile))
        gfp_high_mask = adata.obs[args.gfp_score_name] >= gfp_high_threshold
        print(
            f"GFP high-score threshold (q={args.high_quantile}): "
            f"{gfp_high_threshold:.4f} ({gfp_high_mask.sum()} cells)"
        )

        gfp_summary = common.summarize_by_celltype(
            adata, args.gfp_score_name, args.cell_type_col, gfp_high_mask
        )
        gfp_summary_path = outdir / f"{prefix}_gfp_score_by_celltype.csv"
        gfp_summary.to_csv(gfp_summary_path, index=False)

        gfp_top_cells = common.top_scoring_cells(
            adata, args.gfp_score_name, args.cell_type_col, args.top_n
        )
        gfp_top_cells_path = outdir / f"{prefix}_gfp_top_scoring_cells.csv"
        gfp_top_cells.to_csv(gfp_top_cells_path, index=False)

        common.plot_score_umap(
            adata,
            args.gfp_score_name,
            outdir / f"{prefix}_umap_gfp_score.png",
            title="GFP reporter score",
            cmap="Greens",
            vmin=args.gfp_score_vmin,
            vmax=args.gfp_score_vmax,
        )
        common.plot_overlay_umap(
            adata,
            args.cell_type_col,
            args.gfp_score_name,
            gfp_high_mask,
            mmv2_palette,
            outdir / f"{prefix}_umap_gfp_overlay.png",
            cmap="Greens",
            vmin=args.gfp_score_vmin,
            vmax=args.gfp_score_vmax,
            title=f"mm.brain.v2 cell types with high {args.gfp_score_name} scorers",
        )

        print(f"Wrote GFP summary: {gfp_summary_path}")
        print(f"Wrote GFP top cells: {gfp_top_cells_path}")
        print("Top cell types by mean GFP score:")
        print(
            gfp_summary[[args.cell_type_col, "mean_score", "n_high_scorers", "pct_high_scorers"]]
            .head(10)
            .to_string(index=False)
        )

    run_batch_highlight_plots(adata, args, prefix, outdir, mmv2_palette)

    print(f"Wrote summary: {summary_path}")
    print(f"Wrote top cells: {top_cells_path}")
    print("Top cell types by mean fusion score:")
    print(summary[[args.cell_type_col, "mean_score", "n_high_scorers", "pct_high_scorers"]].head(10).to_string(index=False))


def main() -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    os.environ.setdefault("NUMBA_CACHE_DIR", "/tmp/numba_cache")
    sc.settings.set_figure_params(dpi=120, facecolor="white")

    args = parse_args()
    outdir = args.outdir or args.h5ad.parent
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or args.h5ad.stem

    print(f"Loading {args.h5ad}")
    adata = sc.read_h5ad(args.h5ad)
    if "X_umap" not in adata.obsm:
        raise KeyError("Expected UMAP coordinates in adata.obsm['X_umap']")
    if args.cell_type_col not in adata.obs.columns:
        raise KeyError(f"Missing obs column: {args.cell_type_col}")

    mmv2_cell_names = load_mmv2_cell_names(args.mmv2_ref)
    mmv2_palette = build_mmv2_palette(mmv2_cell_names)
    print(f"Loaded mm.brain.v2 palette for {len(mmv2_cell_names)} cell names")

    run_signature_analysis(adata, args, prefix, outdir, mmv2_palette)


if __name__ == "__main__":
    main()
