#!/usr/bin/env python3
"""UMAP gene expression with focal cell-type highlight and optional obs overlay.

Primary layer: one obs column + focal category, colored by gene expression.
Optional secondary layer: any other obs column + category value in neon on top.

Interactive HTML: neon overlay refilters on click to match the highlighted primary
cell type unless --overlay-global is set.

Requires precomputed UMAP in adata.obsm['X_umap'].

Examples:
  python scripts/umap_gene_celltype_v2.py --h5ad object.h5ad --gene Ptprc --log \\
      --focal-cell-type Glut --overlay-col rabies_assignment --overlay-value positive \\
      --summary-csv --interactive-html
  python scripts/umap_gene_celltype_v2.py --h5ad object.h5ad --gene Ptprc --log \\
      --focal-cell-type all --overlay-col rabies_assignment --overlay-value positive
  python scripts/umap_gene_celltype_v2.py --h5ad object.h5ad --gene none \\
      --focal-cell-type Glut --overlay-col rabies_assignment --overlay-value positive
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
from matplotlib.lines import Line2D

import umap_analysis_allen_fusion93 as allen
import umap_gene_score as ugs

PLOT_COL = ugs.PLOT_COL
FOCAL_ALL = "all"
GENE_NONE = "none"
FOCAL_SOLID_COLOR = "#000000" #temp #"#4575b4" #blue


def is_gene_none(gene: str) -> bool:
    return gene.strip().lower() == GENE_NONE


def is_focal_all(focal_type: str) -> bool:
    return focal_type.strip().lower() == FOCAL_ALL


def primary_fg_mask(cell_types: pd.Series, focal_type: str) -> np.ndarray:
    if is_focal_all(focal_type):
        return np.ones(len(cell_types), dtype=bool)
    return (cell_types.astype(str) == focal_type).to_numpy()


def focal_display_label(focal_type: str) -> str:
    return "all cell types" if is_focal_all(focal_type) else focal_type


def _build_interactive_script(
    focal_type: str | None = None,
    cell_type_col: str = "cell_type",
    score_label: str = "score",
    *,
    has_overlay: bool = False,
    overlay_global: bool = False,
    overlay_trace_index: int = 1,
    has_gene_score: bool = True,
) -> str:
    focal_js = json.dumps(focal_type)
    col_js = json.dumps(cell_type_col)
    score_js = json.dumps(score_label)
    has_overlay_js = "true" if has_overlay else "false"
    overlay_global_js = "true" if overlay_global else "false"
    has_gene_score_js = "true" if has_gene_score else "false"
    return f"""
(function() {{
    var gd = document.getElementsByClassName('plotly-graph-div')[0];
    var defaultOpacity = 0.75;
    var fadedOpacity = 0.08;
    var defaultSize = 4;
    var highlightSize = 6;
    var highlightOpacity = 0.95;
    var overlayFullOpacity = 0.95;
    var FOCAL_TYPE = {focal_js};
    var CELL_TYPE_COL = {col_js};
    var SCORE_LABEL = {score_js};
    var HAS_OVERLAY = {has_overlay_js};
    var OVERLAY_GLOBAL = {overlay_global_js};
    var OVERLAY_IDX = {overlay_trace_index};
    var HAS_GENE_SCORE = {has_gene_score_js};

    var scoreLabel = document.createElement('div');
    scoreLabel.style.cssText = 'margin:8px;font-size:18px;font-weight:600;';
    scoreLabel.textContent = 'score: ' + SCORE_LABEL;

    var cellTypeLabel = document.createElement('div');
    cellTypeLabel.style.cssText = 'margin:8px;font-size:18px;font-weight:600;';

    function setCellTypeLabel(cellType) {{
        cellTypeLabel.textContent = CELL_TYPE_COL + ': ' + cellType;
    }}

    function updateOverlayForCellType(cellType) {{
        if (!HAS_OVERLAY || OVERLAY_GLOBAL || !gd.data[OVERLAY_IDX]) return;
        var ocd = gd.data[OVERLAY_IDX].customdata;
        var oop = ocd.map(function(row) {{
            return row[0] === cellType ? overlayFullOpacity : 0;
        }});
        Plotly.restyle(gd, 'marker.opacity', [oop], [OVERLAY_IDX]);
    }}

    function resetOverlayOpacity() {{
        if (!HAS_OVERLAY || !gd.data[OVERLAY_IDX]) return;
        var ocd = gd.data[OVERLAY_IDX].customdata;
        var n = ocd.length;
        if (OVERLAY_GLOBAL) {{
            Plotly.restyle(gd, 'marker.opacity', [Array(n).fill(overlayFullOpacity)], [OVERLAY_IDX]);
        }} else if (FOCAL_TYPE) {{
            updateOverlayForCellType(FOCAL_TYPE);
        }} else {{
            Plotly.restyle(gd, 'marker.opacity', [Array(n).fill(overlayFullOpacity)], [OVERLAY_IDX]);
        }}
    }}

    function highlightCellType(cellType) {{
        var customdata = gd.data[0].customdata;
        var opacities = customdata.map(function(row) {{
            return row[0] === cellType ? highlightOpacity : fadedOpacity;
        }});
        var sizes = customdata.map(function(row) {{
            return row[0] === cellType ? highlightSize : defaultSize;
        }});
        Plotly.restyle(gd, 'marker.opacity', [opacities], [0]);
        Plotly.restyle(gd, 'marker.size', [sizes], [0]);
        setCellTypeLabel(cellType);
        updateOverlayForCellType(cellType);
    }}

    function resetHighlight() {{
        var n = gd.data[0].customdata.length;
        Plotly.restyle(gd, 'marker.opacity', [Array(n).fill(defaultOpacity)], [0]);
        Plotly.restyle(gd, 'marker.size', [defaultSize], [0]);
        Plotly.relayout(gd, {{annotations: []}});
        setCellTypeLabel('All');
        resetOverlayOpacity();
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
        if (pt.curveNumber !== 0) return;
        var cellType = pt.customdata[0];
        var barcodeIdx = 1;
        if (HAS_GENE_SCORE) barcodeIdx += 1;
        if (HAS_OVERLAY) barcodeIdx += 1;
        var barcode = pt.customdata[barcodeIdx];
        highlightCellType(cellType);
        var label = HAS_GENE_SCORE
            ? (cellType + '<br>' + pt.customdata[1] + '<br>' + barcode)
            : (cellType + '<br>' + barcode);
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
        resetOverlayOpacity();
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


def validate_focal_value(series: pd.Series, value: str, label: str) -> None:
    if is_focal_all(value):
        return
    available = sorted(series.astype(str).unique().tolist())
    if value not in available:
        raise ValueError(
            f"{label} not found: {value!r}\n"
            f"Available values ({len(available)}):\n  "
            + "\n  ".join(available)
        )


def overlay_enabled(args: argparse.Namespace) -> bool:
    return args.overlay_col is not None and args.overlay_value is not None


def validate_overlay_args(args: argparse.Namespace) -> None:
    has_col = args.overlay_col is not None
    has_val = args.overlay_value is not None
    if has_col ^ has_val:
        raise ValueError("--overlay-col and --overlay-value must be provided together")


def build_overlay_mask(
    adata: sc.AnnData,
    overlay_col: str,
    overlay_value: str,
    fg_mask: np.ndarray,
    overlay_global: bool,
) -> np.ndarray:
    mask = (adata.obs[overlay_col].astype(str) == overlay_value).to_numpy()
    if not overlay_global:
        mask &= fg_mask
    return mask


def summarize_cross(
    adata: sc.AnnData,
    score_col: str,
    cell_type_col: str,
    overlay_col: str,
    overlay_value: str | None,
) -> pd.DataFrame:
    df = adata.obs[[cell_type_col, overlay_col, score_col]].copy()
    df[cell_type_col] = df[cell_type_col].astype(str)
    df[overlay_col] = df[overlay_col].astype(str)
    summary = (
        df.groupby([cell_type_col, overlay_col], observed=True)
        .agg(
            n_cells=(score_col, "size"),
            mean_score=(score_col, "mean"),
            median_score=(score_col, "median"),
            max_score=(score_col, "max"),
        )
        .reset_index()
    )
    if overlay_value is not None:
        summary["is_overlay_highlight"] = summary[overlay_col] == overlay_value
    return summary.sort_values([cell_type_col, overlay_col])


def plot_gene_umap_celltype_highlight_v2(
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
    overlay_col: str | None = None,
    overlay_value: str | None = None,
    overlay_color: str = "#39FF14",
    overlay_size: float = 6.0,
    overlay_global: bool = False,
    use_gene_score: bool = True,
    focal_solid_color: str = FOCAL_SOLID_COLOR,
) -> None:
    umap = adata.obsm["X_umap"]
    cell_types = adata.obs[cell_type_col].astype(str)
    fg_mask = primary_fg_mask(cell_types, focal_type)

    fig, ax = plt.subplots(figsize=(10, 8))
    sc_plot = None
    if use_gene_score:
        scores = adata.obs[score_col].to_numpy()
        color_vmin = vmin if vmin is not None else float(np.min(scores))
        color_vmax = vmax if vmax is not None else float(np.max(scores))
        if is_focal_all(focal_type):
            sc_plot = ax.scatter(
                umap[:, 0],
                umap[:, 1],
                c=scores,
                cmap=cmap,
                s=foreground_size,
                alpha=0.95,
                linewidths=0,
                rasterized=True,
                vmin=color_vmin,
                vmax=color_vmax,
            )
        else:
            bg_mask = ~fg_mask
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
        if sc_plot is not None:
            fig.colorbar(sc_plot, ax=ax, label=colorbar_label or score_col, shrink=0.8)
    elif is_focal_all(focal_type):
        ax.scatter(
            umap[:, 0],
            umap[:, 1],
            c=focal_solid_color,
            s=foreground_size,
            alpha=0.95,
            linewidths=0,
            rasterized=True,
        )
    else:
        bg_mask = ~fg_mask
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
            ax.scatter(
                umap[fg_mask, 0],
                umap[fg_mask, 1],
                c=focal_solid_color,
                s=foreground_size,
                alpha=0.95,
                linewidths=0,
                rasterized=True,
            )

    legend_handles: list[Line2D] = []
    if overlay_col is not None and overlay_value is not None:
        overlay_mask = build_overlay_mask(
            adata, overlay_col, overlay_value, fg_mask, overlay_global
        )
        if overlay_mask.any():
            ax.scatter(
                umap[overlay_mask, 0],
                umap[overlay_mask, 1],
                c=overlay_color,
                s=overlay_size,
                alpha=0.95,
                linewidths=0.5,
                edgecolors="black",
                rasterized=True,
                zorder=10,
            )
            legend_handles.append(
                Line2D(
                    [0],
                    [0],
                    marker="o",
                    color="w",
                    markerfacecolor=overlay_color,
                    markeredgecolor="black",
                    markersize=8,
                    label=f"{overlay_col}={overlay_value}",
                )
            )
            print(f"Overlay: {overlay_mask.sum()} cells ({overlay_col}={overlay_value!r})")

    if legend_handles:
        ax.legend(handles=legend_handles, loc="upper right", frameon=True, fontsize=8)

    default_title = (
        f"{score_col} — {focal_display_label(focal_type)}"
        if use_gene_score
        else f"cell types — {focal_display_label(focal_type)}"
    )
    ax.set_title(title or default_title)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    _save_figure(fig, outpath)


def plot_interactive_gene_umap_v2(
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
    overlay_col: str | None = None,
    overlay_value: str | None = None,
    overlay_color: str = "#39FF14",
    overlay_size: float = 8.0,
    overlay_global: bool = False,
    focal_type_for_mask: str = "all",
    use_gene_score: bool = True,
    focal_solid_color: str = FOCAL_SOLID_COLOR,
) -> None:
    try:
        import plotly.express as px
        import plotly.graph_objects as go
    except ImportError as exc:
        raise ImportError(
            "plotly is required for --interactive-html. Install with: conda install plotly"
        ) from exc

    umap = adata.obsm["X_umap"]
    optional_cols = [c for c in ["batch", "orig.ident"] if c in adata.obs.columns]
    data: dict[str, np.ndarray] = {
        "UMAP1": umap[:, 0],
        "UMAP2": umap[:, 1],
        cell_type_col: adata.obs[cell_type_col].astype(str).to_numpy(),
        "barcode": adata.obs_names.to_numpy(),
    }
    if use_gene_score:
        data[score_col] = adata.obs[score_col].astype(float).to_numpy()
    if overlay_col is not None:
        data[overlay_col] = adata.obs[overlay_col].astype(str).to_numpy()
    df = pd.DataFrame(data)
    for col in optional_cols:
        df[col] = adata.obs[col].astype(str).to_numpy()

    n_total = len(df)
    if max_cells > 0 and n_total > max_cells:
        df = df.sample(max_cells, random_state=random_state)
        print(f"Interactive plot: subsampled {max_cells} / {n_total} cells")

    hover_cols: dict[str, bool | str] = {cell_type_col: True, "barcode": True}
    if use_gene_score:
        hover_cols[score_col] = ":.4f"
    if overlay_col is not None:
        hover_cols[overlay_col] = True
    for col in optional_cols:
        hover_cols[col] = True

    if use_gene_score:
        custom_cols = [cell_type_col, score_col, "barcode"]
        if overlay_col is not None:
            custom_cols.insert(2, overlay_col)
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
            custom_data=custom_cols,
            title="Click cell to highlight primary cell type; Escape or Reset to clear",
            render_mode="webgl" if len(df) > 10000 else "auto",
        )
        if overlay_col is not None:
            hovertemplate = (
                f"<b>{cell_type_col}</b>: %{{customdata[0]}}<br>"
                f"<b>{overlay_col}</b>: %{{customdata[2]}}<br>"
                f"<b>{label}</b>: %{{customdata[1]:.4f}}<br>"
                "<b>barcode</b>: %{customdata[3]}<extra></extra>"
            )
        else:
            hovertemplate = (
                f"<b>{cell_type_col}</b>: %{{customdata[0]}}<br>"
                f"<b>{label}</b>: %{{customdata[1]:.4f}}<br>"
                "<b>barcode</b>: %{customdata[2]}<extra></extra>"
            )
        trace_name = "expression"
    else:
        custom_cols = [cell_type_col, "barcode"]
        if overlay_col is not None:
            custom_cols.insert(1, overlay_col)
        fig = px.scatter(
            df,
            x="UMAP1",
            y="UMAP2",
            color_discrete_sequence=[focal_solid_color],
            hover_data=hover_cols,
            custom_data=custom_cols,
            title="Click cell to highlight primary cell type; Escape or Reset to clear",
            render_mode="webgl" if len(df) > 10000 else "auto",
        )
        if overlay_col is not None:
            hovertemplate = (
                f"<b>{cell_type_col}</b>: %{{customdata[0]}}<br>"
                f"<b>{overlay_col}</b>: %{{customdata[1]}}<br>"
                "<b>barcode</b>: %{customdata[2]}<extra></extra>"
            )
        else:
            hovertemplate = (
                f"<b>{cell_type_col}</b>: %{{customdata[0]}}<br>"
                "<b>barcode</b>: %{customdata[1]}<extra></extra>"
            )
        trace_name = "cells"

    fig.update_traces(
        marker={"size": 4, "opacity": 0.75},
        hovertemplate=hovertemplate,
        name=trace_name,
    )

    has_overlay = overlay_col is not None and overlay_value is not None
    if has_overlay:
        overlay_match = (df[overlay_col].astype(str) == overlay_value).to_numpy()
        if overlay_match.any():
            sub = df.loc[overlay_match]
            fg_mask = primary_fg_mask(sub[cell_type_col], focal_type_for_mask)
            if overlay_global:
                overlay_opacities = np.full(len(sub), 0.95)
            else:
                overlay_opacities = np.where(fg_mask, 0.95, 0.0)
            if use_gene_score:
                overlay_custom = np.stack(
                    [
                        sub[cell_type_col].to_numpy(),
                        sub[score_col].astype(float).to_numpy(),
                        sub[overlay_col].to_numpy(),
                        sub["barcode"].to_numpy(),
                    ],
                    axis=-1,
                )
                overlay_hover = (
                    f"<b>{cell_type_col}</b>: %{{customdata[0]}}<br>"
                    f"<b>{overlay_col}</b>: %{{customdata[2]}}<br>"
                    f"<b>{label}</b>: %{{customdata[1]:.4f}}<br>"
                    "<b>barcode</b>: %{customdata[3]}<extra></extra>"
                )
            else:
                overlay_custom = np.stack(
                    [
                        sub[cell_type_col].to_numpy(),
                        sub[overlay_col].to_numpy(),
                        sub["barcode"].to_numpy(),
                    ],
                    axis=-1,
                )
                overlay_hover = (
                    f"<b>{cell_type_col}</b>: %{{customdata[0]}}<br>"
                    f"<b>{overlay_col}</b>: %{{customdata[1]}}<br>"
                    "<b>barcode</b>: %{customdata[2]}<extra></extra>"
                )
            fig.add_trace(
                go.Scattergl(
                    x=sub["UMAP1"],
                    y=sub["UMAP2"],
                    mode="markers",
                    name=f"{overlay_col}={overlay_value}",
                    marker={
                        "color": overlay_color,
                        "size": overlay_size,
                        "opacity": overlay_opacities,
                        "line": {"width": 0.5, "color": "black"},
                    },
                    customdata=overlay_custom,
                    hovertemplate=overlay_hover,
                )
            )

    fig.update_layout(clickmode="event+select")

    outpath.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(
        outpath,
        include_plotlyjs="cdn",
        post_script=_build_interactive_script(
            focal_type,
            cell_type_col,
            label,
            has_overlay=has_overlay,
            overlay_global=overlay_global,
            has_gene_score=use_gene_score,
        ),
        config={"scrollZoom": True},
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="UMAP gene expression with focal highlight and optional obs overlay."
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
    parser.add_argument("--cell-type-col", default="cell_type", help="Primary annotation column in adata.obs")
    parser.add_argument(
        "--focal-cell-type",
        required=True,
        help=(
            "Primary category to highlight with expression coloring (others faded), "
            "or 'all' to color every cell by expression"
        ),
    )
    parser.add_argument(
        "--overlay-col",
        default=None,
        help="Optional second obs column for neon overlay (any categorical obs column)",
    )
    parser.add_argument(
        "--overlay-value",
        default=None,
        help="Category value in --overlay-col to draw in neon on top",
    )
    parser.add_argument("--overlay-color", default="#39FF14", help="Neon overlay color (default: #39FF14)")
    parser.add_argument("--overlay-size", type=float, default=6.0, help="Neon overlay marker size (default: 6)")
    parser.add_argument(
        "--overlay-global",
        action="store_true",
        help=(
            "Draw neon overlay on all matching overlay-value cells UMAP-wide "
            "(default: only within primary focal foreground)"
        ),
    )
    parser.add_argument(
        "--high-quantile",
        type=float,
        default=0.9,
        help="Quantile threshold for high expressers in summary CSV (default: 0.9)",
    )
    parser.add_argument("--summary-csv", action="store_true", help="Write per-cell-type expression summary CSV")
    parser.add_argument(
        "--summary-cross-csv",
        action="store_true",
        help="Write cross-tab summary: primary cell type x overlay column",
    )
    parser.add_argument("--interactive-html", action="store_true", help="Write standalone interactive Plotly HTML")
    parser.add_argument(
        "--interactive-max-cells",
        type=int,
        default=50000,
        help="Max cells in interactive plot; 0 disables subsampling (default: 50000)",
    )

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--gene",
        help="Single gene symbol, or 'none' to skip expression/score coloring",
    )
    group.add_argument("--gene-list", type=Path, help="Gene list file (.txt or .xlsx)")
    return parser.parse_args()


def main() -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    sc.set_figure_params(dpi=120, facecolor="white")

    args = parse_args()
    validate_overlay_args(args)
    use_overlay = overlay_enabled(args)

    outdir = args.outdir or args.h5ad.parent
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.h5ad.stem

    print(f"Loading {args.h5ad}")
    adata = sc.read_h5ad(args.h5ad)
    if "X_umap" not in adata.obsm:
        raise KeyError("Expected UMAP in adata.obsm['X_umap']")
    if args.cell_type_col not in adata.obs.columns:
        raise KeyError(f"Missing obs column: {args.cell_type_col}")

    validate_focal_value(
        adata.obs[args.cell_type_col],
        args.focal_cell_type,
        f"Focal value in {args.cell_type_col!r}",
    )

    if use_overlay:
        if args.overlay_col not in adata.obs.columns:
            raise KeyError(f"Missing obs column: {args.overlay_col}")
        validate_focal_value(
            adata.obs[args.overlay_col],
            args.overlay_value,
            f"Overlay value in {args.overlay_col!r}",
        )

    use_gene_score = True
    if args.gene is not None:
        if is_gene_none(args.gene):
            use_gene_score = False
            label = GENE_NONE
            colorbar_label = "no gene score"
            print("Skipping gene expression/score (--gene none)")
        else:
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

    if use_gene_score:
        values = adata.obs[PLOT_COL].astype(float)
        print(f"Range: {values.min():.4f} – {values.max():.4f} (median {values.median():.4f})")

    focal_slug = FOCAL_ALL if is_focal_all(args.focal_cell_type) else allen.sanitize_filename(
        args.focal_cell_type
    )
    plot_title_suffix = focal_display_label(args.focal_cell_type)
    interactive_focal = None if is_focal_all(args.focal_cell_type) else args.focal_cell_type
    if use_overlay:
        overlay_col_slug = allen.sanitize_filename(args.overlay_col)
        overlay_val_slug = allen.sanitize_filename(args.overlay_value)
        focal_out = (
            outdir
            / f"{prefix}_umap_{label}_{focal_slug}_overlay_{overlay_col_slug}_{overlay_val_slug}.png"
        )
        html_out = (
            outdir
            / f"{prefix}_umap_{label}_interactive_overlay_{overlay_col_slug}_{overlay_val_slug}.html"
        )
    else:
        focal_out = outdir / f"{prefix}_umap_{label}_{focal_slug}.png"
        html_out = outdir / f"{prefix}_umap_{label}_interactive.html"

    plot_gene_umap_celltype_highlight_v2(
        adata,
        PLOT_COL,
        args.cell_type_col,
        args.focal_cell_type,
        focal_out,
        title=f"{colorbar_label} — {plot_title_suffix}",
        cmap=args.cmap,
        vmin=args.vmin,
        vmax=args.vmax,
        colorbar_label=colorbar_label,
        overlay_col=args.overlay_col if use_overlay else None,
        overlay_value=args.overlay_value if use_overlay else None,
        overlay_color=args.overlay_color,
        overlay_size=args.overlay_size,
        overlay_global=args.overlay_global,
        use_gene_score=use_gene_score,
    )
    print(f"Wrote {focal_out}")

    if args.summary_csv:
        if not use_gene_score:
            print("Skipping --summary-csv: no gene score (--gene none)")
        else:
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

    if args.summary_cross_csv:
        if not use_overlay:
            raise ValueError("--summary-cross-csv requires --overlay-col and --overlay-value")
        if not use_gene_score:
            print("Skipping --summary-cross-csv: no gene score (--gene none)")
        else:
            cross = summarize_cross(
                adata,
                PLOT_COL,
                args.cell_type_col,
                args.overlay_col,
                args.overlay_value,
            )
            cross_path = outdir / f"{prefix}_{label}_by_{args.cell_type_col}_x_{args.overlay_col}.csv"
            cross.to_csv(cross_path, index=False)
            print(f"Wrote {cross_path}")

    if args.interactive_html:
        plot_interactive_gene_umap_v2(
            adata,
            PLOT_COL,
            args.cell_type_col,
            html_out,
            label=colorbar_label,
            focal_type=interactive_focal,
            vmin=args.vmin,
            vmax=args.vmax,
            max_cells=args.interactive_max_cells,
            overlay_col=args.overlay_col if use_overlay else None,
            overlay_value=args.overlay_value if use_overlay else None,
            overlay_color=args.overlay_color,
            overlay_global=args.overlay_global,
            focal_type_for_mask=args.focal_cell_type,
            use_gene_score=use_gene_score,
        )
        print(f"Wrote {html_out}")


if __name__ == "__main__":
    main()
