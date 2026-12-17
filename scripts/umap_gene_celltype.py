#!/usr/bin/env python3
"""UMAP gene expression with cell-type focal highlight and interactive HTML.

Requires precomputed UMAP in adata.obsm['X_umap'] and cell-type annotations in obs.

Examples:
  python umap_gene_celltype.py --h5ad object.h5ad --gene Ptprc \\
      --focal-cell-type "Microglia NN" --summary-csv --interactive-html
  python umap_gene_celltype.py --h5ad object.h5ad --gene-list genes.txt \\
      --focal-cell-type "Lymphoid NN" --cell-type-col cell_type
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

import umap_analysis_allen_fusion93 as allen
import umap_gene_score as ugs

PLOT_COL = ugs.PLOT_COL

def _build_interactive_script(
    focal_type: str | None = None,
    cell_type_col: str = "cell_type",
    score_label: str = "score",
) -> str:
    focal_js = json.dumps(focal_type)
    col_js = json.dumps(cell_type_col)
    score_js = json.dumps(score_label)
    return f"""
(function() {{
    var gd = document.getElementsByClassName('plotly-graph-div')[0];
    var defaultOpacity = 0.75;
    var fadedOpacity = 0.08;
    var defaultSize = 4;
    var highlightSize = 6;
    var highlightOpacity = 0.95;
    var FOCAL_TYPE = {focal_js};
    var CELL_TYPE_COL = {col_js};
    var SCORE_LABEL = {score_js};

    var scoreLabel = document.createElement('div');
    scoreLabel.style.cssText = 'margin:8px;font-size:18px;font-weight:600;';
    scoreLabel.textContent = 'score: ' + SCORE_LABEL;

    var cellTypeLabel = document.createElement('div');
    cellTypeLabel.style.cssText = 'margin:8px;font-size:18px;font-weight:600;';

    function setCellTypeLabel(cellType) {{
        cellTypeLabel.textContent = CELL_TYPE_COL + ': ' + cellType;
    }}

    function highlightCellType(cellType) {{
        var customdata = gd.data[0].customdata;
        var opacities = customdata.map(function(row) {{
            return row[0] === cellType ? highlightOpacity : fadedOpacity;
        }});
        var sizes = customdata.map(function(row) {{
            return row[0] === cellType ? highlightSize : defaultSize;
        }});
        Plotly.restyle(gd, {{
            'marker.opacity': [opacities],
            'marker.size': [sizes]
        }});
        setCellTypeLabel(cellType);
    }}

    function resetHighlight() {{
        var n = gd.data[0].customdata.length;
        Plotly.restyle(gd, {{
            'marker.opacity': [Array(n).fill(defaultOpacity)],
            'marker.size': [defaultSize]
        }});
        Plotly.relayout(gd, {{annotations: []}});
        setCellTypeLabel('All');
    }}

    var btn = document.createElement('button');
    btn.textContent = 'Reset highlight';
    btn.style.cssText = 'margin:8px;padding:4px 12px;cursor:pointer;';
    btn.onclick = resetHighlight;
    gd.parentNode.insertBefore(btn, gd);
    gd.parentNode.insertBefore(cellTypeLabel, gd);
    gd.parentNode.insertBefore(scoreLabel, gd);

    document.addEventListener('keydown', function(e) {{
        if (e.key === 'Escape') resetHighlight();
    }});

    gd.on('plotly_click', function(data) {{
        var pt = data.points[0];
        if (!pt) return;
        var cellType = pt.customdata[0];
        var expr = pt.customdata[1];
        var barcode = pt.customdata[2];
        highlightCellType(cellType);
        var label = cellType + '<br>' + expr + '<br>' + barcode;
        Plotly.relayout(gd, {{
            annotations: [{{
                x: pt.x,
                y: pt.y,
                text: label,
                showarrow: true,
                arrowhead: 2,
                ax: 0,
                ay: -40,
                bgcolor: 'rgba(255,255,255,0.85)',
                bordercolor: '#333',
                borderwidth: 1,
                font: {{size: 11}}
            }}]
        }});
    }});

    if (FOCAL_TYPE) {{
        highlightCellType(FOCAL_TYPE);
    }} else {{
        setCellTypeLabel('All');
    }}
}})();
"""


def _save_figure(fig: plt.Figure, outpath: Path) -> None:
    save_kwargs = {"dpi": 300, "bbox_inches": "tight"}
    try:
        fig.savefig(outpath, **save_kwargs, limitsize=False)
    except TypeError:
        fig.savefig(outpath, **save_kwargs)
    plt.close(fig)


def validate_focal_cell_type(cell_types: pd.Series, focal_type: str) -> None:
    available = sorted(cell_types.astype(str).unique().tolist())
    if focal_type not in available:
        raise ValueError(
            f"Focal cell type not found: {focal_type!r}\n"
            f"Available types ({len(available)}):\n  "
            + "\n  ".join(available)
        )


def plot_gene_umap_celltype_highlight(
    adata: sc.AnnData,
    score_col: str,
    cell_type_col: str,
    focal_type: str,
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
    colorbar_label: str | None = None,
) -> None:
    umap = adata.obsm["X_umap"]
    cell_types = adata.obs[cell_type_col].astype(str)
    scores = adata.obs[score_col].to_numpy()
    bg_mask = (cell_types != focal_type).to_numpy()
    fg_mask = (cell_types == focal_type).to_numpy()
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
        fig.colorbar(sc_plot, ax=ax, label=colorbar_label or score_col, shrink=0.8)

    ax.set_title(title or f"{score_col} — {focal_type}")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    _save_figure(fig, outpath)


def plot_interactive_gene_umap(
    adata: sc.AnnData,
    score_col: str,
    cell_type_col: str,
    outpath: Path,
    *,
    label: str,
    focal_type: str | None = None,
    vmin: float | None = None,
    vmax: float | None = None,
    max_cells: int = 50000,
    random_state: int = 0,
) -> None:
    try:
        import plotly.express as px
    except ImportError as exc:
        raise ImportError(
            "plotly is required for --interactive-html. Install with: conda install plotly"
        ) from exc

    umap = adata.obsm["X_umap"]
    optional_cols = [c for c in ["batch", "orig.ident"] if c in adata.obs.columns]
    df = pd.DataFrame(
        {
            "UMAP1": umap[:, 0],
            "UMAP2": umap[:, 1],
            score_col: adata.obs[score_col].astype(float).to_numpy(),
            cell_type_col: adata.obs[cell_type_col].astype(str).to_numpy(),
            "barcode": adata.obs_names.to_numpy(),
        }
    )
    for col in optional_cols:
        df[col] = adata.obs[col].astype(str).to_numpy()

    n_total = len(df)
    if max_cells > 0 and n_total > max_cells:
        df = df.sample(max_cells, random_state=random_state)
        print(f"Interactive plot: subsampled {max_cells} / {n_total} cells")

    hover_cols = {
        cell_type_col: True,
        score_col: ":.4f",
        "barcode": True,
    }
    for col in optional_cols:
        hover_cols[col] = True

    scores = df[score_col].astype(float)
    color_vmin = vmin if vmin is not None else float(scores.min())
    color_vmax = vmax if vmax is not None else float(scores.max())

    fig = px.scatter(
        df,
        x="UMAP1",
        y="UMAP2",
        color=score_col,
        color_continuous_scale="Inferno",
        range_color=[color_vmin, color_vmax],
        hover_data=hover_cols,
        custom_data=[cell_type_col, score_col, "barcode"],
        title="Click cell to highlight cell type; Escape or Reset to clear",
        render_mode="webgl" if len(df) > 10000 else "auto",
    )
    fig.update_traces(
        marker={"size": 4, "opacity": 0.75},
        hovertemplate=(
            f"<b>{cell_type_col}</b>: %{{customdata[0]}}<br>"
            f"<b>{label}</b>: %{{customdata[1]:.4f}}<br>"
            "<b>barcode</b>: %{customdata[2]}<extra></extra>"
        ),
    )
    fig.update_layout(clickmode="event+select")

    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(
        outpath,
        include_plotlyjs="cdn",
        post_script=_build_interactive_script(focal_type, cell_type_col, label),
        config={"scrollZoom": True},
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="UMAP gene expression with cell-type focal highlight and interactive HTML."
    )
    parser.add_argument("--h5ad", type=Path, required=True, help="Input .h5ad with X_umap")
    parser.add_argument("--outdir", type=Path, default=None, help="Output directory (default: h5ad parent)")
    parser.add_argument("--layer", default=None, help="Expression layer (optional)")
    parser.add_argument("--cmap", default="inferno", help="Colormap for focal plot (default: inferno)")
    parser.add_argument("--vmin", type=float, default=None, help="Color scale min")
    parser.add_argument("--vmax", type=float, default=None, help="Color scale max")
    parser.add_argument(
        "--log",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Apply log1p to gene expression or gene-list score (default: on)",
    )
    parser.add_argument("--cell-type-col", default="cell_type", help="Cell-type annotation column in adata.obs")
    parser.add_argument(
        "--focal-cell-type",
        required=True,
        help="Cell type to highlight with expression coloring; all others faded",
    )
    parser.add_argument(
        "--high-quantile",
        type=float,
        default=0.9,
        help="Quantile threshold for high expressers in summary CSV (default: 0.9)",
    )
    parser.add_argument("--summary-csv", action="store_true", help="Write per-cell-type expression summary CSV")
    parser.add_argument("--interactive-html", action="store_true", help="Write standalone interactive Plotly HTML")
    parser.add_argument(
        "--interactive-max-cells",
        type=int,
        default=50000,
        help="Max cells in interactive plot; 0 disables subsampling (default: 50000)",
    )

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--gene", help="Single gene symbol")
    group.add_argument("--gene-list", type=Path, help="Gene list file (.txt or .xlsx)")
    return parser.parse_args()


def main() -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    sc.set_figure_params(dpi=120, facecolor="white")

    args = parse_args()
    outdir = args.outdir or args.h5ad.parent
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.h5ad.stem

    print(f"Loading {args.h5ad}")
    adata = sc.read_h5ad(args.h5ad)
    if "X_umap" not in adata.obsm:
        raise KeyError("Expected UMAP in adata.obsm['X_umap']")
    if args.cell_type_col not in adata.obs.columns:
        raise KeyError(f"Missing obs column: {args.cell_type_col}")

    validate_focal_cell_type(adata.obs[args.cell_type_col], args.focal_cell_type)

    if args.gene is not None:
        match = ugs.find_gene(args.gene, adata.var_names)
        if match is None:
            raise ValueError(f"Gene not found: {args.gene}")
        adata.obs[PLOT_COL] = ugs.get_expression(adata, args.gene, args.layer, args.log)
        label = match
        log_suffix = " (log1p)" if args.log else ""
        colorbar_label = f"{match}{log_suffix}"
        print(f"Computed expression for {match}{log_suffix}")
    else:
        genes = ugs.load_genes(args.gene_list)
        present = ugs.score_gene_list(adata, genes, args.layer, args.log)
        label = args.gene_list.stem
        log_suffix = " (log1p)" if args.log else ""
        colorbar_label = f"{label} score{log_suffix}"
        print(f"Scored {len(present)} / {len(genes)} genes from {args.gene_list}{log_suffix}")

    values = adata.obs[PLOT_COL].astype(float)
    print(f"Range: {values.min():.4f} – {values.max():.4f} (median {values.median():.4f})")

    focal_slug = allen.sanitize_filename(args.focal_cell_type)
    focal_out = outdir / f"{prefix}_umap_{label}_{focal_slug}.png"
    plot_gene_umap_celltype_highlight(
        adata,
        PLOT_COL,
        args.cell_type_col,
        args.focal_cell_type,
        focal_out,
        title=f"{colorbar_label} — {args.focal_cell_type}",
        cmap=args.cmap,
        vmin=args.vmin,
        vmax=args.vmax,
        colorbar_label=colorbar_label,
    )
    print(f"Wrote {focal_out}")

    if args.summary_csv:
        high_threshold = float(np.quantile(values, args.high_quantile))
        high_mask = values >= high_threshold
        print(f"High-score threshold (q={args.high_quantile}): {high_threshold:.4f} ({high_mask.sum()} cells)")
        summary = allen.summarize_by_celltype(adata, PLOT_COL, args.cell_type_col, high_mask)
        summary_path = outdir / f"{prefix}_{label}_by_celltype.csv"
        summary.to_csv(summary_path, index=False)
        print(f"Wrote {summary_path}")
        print(
            summary[[args.cell_type_col, "mean_score", "n_high_scorers", "pct_high_scorers"]]
            .head(10)
            .to_string(index=False)
        )

    if args.interactive_html:
        html_out = outdir / f"{prefix}_umap_{label}_interactive.html"
        plot_interactive_gene_umap(
            adata,
            PLOT_COL,
            args.cell_type_col,
            html_out,
            label=colorbar_label,
            focal_type=args.focal_cell_type,
            vmin=args.vmin,
            vmax=args.vmax,
            max_cells=args.interactive_max_cells,
        )
        print(f"Wrote {html_out}")


if __name__ == "__main__":
    main()
