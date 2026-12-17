#!/usr/bin/env python3
"""Dot plot of top DE markers per cell type from an integrated .h5ad.

Uses scanpy rank_genes_groups (default Wilcoxon) and plots expression with
sc.pl.dotplot (size = fraction expressing, color = mean expression).

Run with the scrna45 conda environment, e.g.:
  conda activate scrna45
  python scripts/dotplot_top_markers.py --h5ad object.h5ad
  python scripts/dotplot_top_markers.py --h5ad object.h5ad --layer SCT_data \\
      --genes Hexb Plxdc2 Gm2629 Nav2 Rapgef5
"""

from __future__ import annotations

import argparse
import gc
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import umap_gene_score as ugs

from umap_analysis_allen_fusion93 import SUBCLASS_COLS

RANK_KEY = "rank_genes_groups"


def set_scanpy_figure_params() -> None:
    if hasattr(sc, "set_figure_params"):
        sc.set_figure_params(dpi=120, facecolor="white")
    else:
        sc.settings.set_figure_params(dpi=120, facecolor="white")


def resolve_layer(adata: sc.AnnData, layer_arg: str | None) -> str | None:
    if layer_arg is not None:
        if layer_arg not in adata.layers and layer_arg != "":
            raise KeyError(f"Layer not found: {layer_arg}; available: {list(adata.layers.keys())}")
        return layer_arg if layer_arg else None
    if "SCT_data" in adata.layers:
        return "SCT_data"
    if "counts" in adata.layers:
        return "counts"
    return None


def layer_looks_like_counts(adata: sc.AnnData, layer: str | None) -> bool:
    if layer == "counts":
        return True
    if layer is None:
        x = adata.X
        sample = x[: min(500, adata.n_obs), : min(500, adata.n_vars)]
        if hasattr(sample, "toarray"):
            sample = sample.toarray()
        vals = np.asarray(sample).ravel()
        if vals.size == 0:
            return True
        if not np.issubdtype(vals.dtype, np.floating):
            return True
        return float(np.nanmax(vals)) > 50
    return False


def slim_adata_inplace(adata: sc.AnnData, layer: str | None) -> None:
    """Drop unused layers/obsm to reduce peak RAM before DE."""
    if layer and layer in adata.layers:
        for name in list(adata.layers.keys()):
            if name != layer:
                del adata.layers[name]
    for key in list(adata.obsm.keys()):
        del adata.obsm[key]
    gc.collect()


def prepare_for_de(
    adata: sc.AnnData,
    layer: str | None,
    *,
    log: bool,
) -> tuple[sc.AnnData, str | None]:
    """Return (adata, layer_for_scanpy) for rank_genes_groups / dotplot."""
    if layer == "SCT_data" and not log:
        return adata, "SCT_data"

    work = adata.copy()
    use_layer = layer

    if layer == "counts":
        work.X = work.layers["counts"].copy()
        use_layer = None
    elif layer is None and "counts" in work.layers and layer_looks_like_counts(work, None):
        work.X = work.layers["counts"].copy()

    if log and layer_looks_like_counts(work, use_layer):
        sc.pp.normalize_total(work, target_sum=1e4)
        sc.pp.log1p(work)
        use_layer = None

    return work, use_layer


def filter_obs_groups(
    adata: sc.AnnData,
    groupby: str,
    *,
    min_cells: int,
    exclude: list[str],
) -> sc.AnnData:
    labels = adata.obs[groupby].astype(str)
    mask = np.ones(adata.n_obs, dtype=bool)
    if exclude:
        mask &= ~labels.isin(exclude).to_numpy()

    labels = labels[mask]
    counts = labels.value_counts()
    valid = counts[counts >= min_cells].index
    dropped = sorted(set(counts.index) - set(valid))
    if dropped:
        print(f"Dropping groups with < {min_cells} cells: {', '.join(dropped)}")

    mask_indices = np.where(mask)[0]
    valid_mask = labels.isin(valid).to_numpy()
    adata = adata[mask_indices[valid_mask]].copy()
    adata.obs[groupby] = adata.obs[groupby].astype(str).astype("category")
    adata.obs[groupby] = adata.obs[groupby].cat.remove_unused_categories()
    return adata


def subsample_for_de(
    adata: sc.AnnData,
    groupby: str,
    max_per_group: int,
    seed: int,
) -> sc.AnnData:
    if max_per_group <= 0:
        return adata
    indices: list[int] = []
    rng = np.random.default_rng(seed)
    for group in adata.obs[groupby].cat.categories:
        idx = np.where(adata.obs[groupby].to_numpy() == group)[0]
        if len(idx) <= max_per_group:
            indices.extend(idx.tolist())
        else:
            indices.extend(rng.choice(idx, size=max_per_group, replace=False).tolist())
    out = adata[np.sort(indices)].copy()
    print(f"DE subsample: {out.n_obs} / {adata.n_obs} cells (max {max_per_group} per group)")
    return out


def rank_genes_by_group(adata: sc.AnnData, groupby: str, key: str = RANK_KEY) -> pd.DataFrame:
    frames = [
        sc.get.rank_genes_groups_df(adata, group=str(group), key=key)
        for group in adata.obs[groupby].cat.categories
    ]
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def top_var_names_dict(
    adata: sc.AnnData,
    groupby: str,
    top_n: int,
    *,
    key: str = RANK_KEY,
) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for group in adata.obs[groupby].cat.categories:
        df = sc.get.rank_genes_groups_df(adata, group=str(group), key=key)
        genes = df["names"].head(top_n).astype(str).tolist()
        out[str(group)] = genes
    return out


def allen_palette(categories) -> dict[str, str]:
    return {str(c): SUBCLASS_COLS.get(str(c), "#CCCCCC") for c in categories}


def resolve_gene_list(adata: sc.AnnData, genes: list[str]) -> tuple[list[str], list[str]]:
    present: list[str] = []
    missing: list[str] = []
    seen: set[str] = set()
    for gene in genes:
        match = ugs.find_gene(gene.strip(), adata.var_names)
        if match is None:
            missing.append(gene)
        elif match not in seen:
            present.append(match)
            seen.add(match)
    return present, missing


def load_gene_args(gene_list: Path | None, genes: list[str]) -> list[str]:
    if gene_list is not None:
        return ugs.load_genes(gene_list)
    return genes


def write_dotplot_figure(
    adata_plot: sc.AnnData,
    *,
    var_names: list[str] | dict[str, list[str]],
    groupby: str,
    layer_plot: str | None,
    palette: dict[str, str],
    standard_scale: str | None,
    fig_w: float,
    fig_h: float,
    outdir: Path,
    prefix: str,
    out_suffix: str,
) -> None:
    dot = sc.pl.dotplot(
        adata_plot,
        var_names=var_names,
        groupby=groupby,
        layer=layer_plot,
        standard_scale=standard_scale,
        dendrogram=False,
        figsize=(fig_w, fig_h),
        return_fig=True,
        show=False,
    )
    color_dotplot_group_labels(dot, palette)
    dot.savefig(
        outdir / f"{prefix}.{out_suffix}.png",
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
    dot.savefig(
        outdir / f"{prefix}.{out_suffix}.pdf",
        bbox_inches="tight",
        facecolor="white",
    )
    plt.close()
    print(f"Wrote {prefix}.{out_suffix}.png / .pdf under {outdir}")


def color_dotplot_group_labels(dot, palette: dict[str, str]) -> None:
    """Allen subclass colors on cell-type x tick labels (not dot face colors)."""
    axes = dot.get_axes()
    main_ax = axes.get("main") if isinstance(axes, dict) else None
    if main_ax is None:
        return
    for tick in main_ax.get_xticklabels():
        color = palette.get(tick.get_text())
        if color is not None:
            tick.set_color(color)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Dot plot of top ranked DE markers per cell type from .h5ad"
    )
    parser.add_argument("--h5ad", type=Path, required=True, help="Input .h5ad")
    parser.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Output directory (default: parent of h5ad)",
    )
    parser.add_argument("--prefix", default=None, help="Output file prefix (default: h5ad stem)")
    parser.add_argument("--cell-type-col", default="cell_type", help="obs column for groups")
    parser.add_argument(
        "--method",
        default="wilcoxon",
        choices=["wilcoxon", "t-test", "logreg", "t-test_overestim_var"],
        help="rank_genes_groups method (default: wilcoxon)",
    )
    parser.add_argument("--top-n", type=int, default=5, help="Top genes per cell type (default: 5)")
    parser.add_argument("--layer", default=None, help="Expression layer (default: auto SCT_data or counts)")
    parser.add_argument(
        "--log",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="log1p normalize counts for DE/plot when not using SCT (default: on)",
    )
    parser.add_argument("--min-cells", type=int, default=10, help="Min cells per group (default: 10)")
    parser.add_argument(
        "--exclude-cell-types",
        action="append",
        default=[],
        help="Cell types to exclude (repeatable)",
    )
    parser.add_argument(
        "--subsample-per-group",
        type=int,
        default=0,
        help="Max cells per group for DE only (0 = all; dot plot uses all cells)",
    )
    parser.add_argument("--subsample-seed", type=int, default=0, help="RNG seed for DE subsample")
    parser.add_argument(
        "--standard-scale",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Scale dot color per gene to 0-1 (default: on)",
    )
    parser.add_argument("--figwidth", type=float, default=None, help="Figure width inches")
    parser.add_argument("--figheight", type=float, default=None, help="Figure height inches")
    parser.add_argument(
        "--genes",
        nargs="+",
        default=None,
        help="Plot these genes only (skip rank_genes_groups), e.g. --genes Hexb Nav2",
    )
    parser.add_argument(
        "--gene-list",
        type=Path,
        default=None,
        help="Gene list file (.txt or .xlsx); skips DE like --genes",
    )
    return parser.parse_args()


def main() -> None:
    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    set_scanpy_figure_params()

    args = parse_args()
    groupby = args.cell_type_col

    print(f"Loading {args.h5ad}")
    adata = sc.read_h5ad(args.h5ad)
    if groupby not in adata.obs.columns:
        raise KeyError(f"Missing obs column: {groupby}")

    layer = resolve_layer(adata, args.layer)
    if layer == "SCT_data" and args.log:
        print("Using layers['SCT_data'] (skipping log1p on counts)")
    apply_log = args.log and layer != "SCT_data"

    adata = filter_obs_groups(
        adata,
        groupby,
        min_cells=args.min_cells,
        exclude=args.exclude_cell_types,
    )
    n_groups = adata.obs[groupby].nunique()
    print(f"Cells: {adata.n_obs}, groups in '{groupby}': {n_groups}")

    slim_adata_inplace(adata, layer)

    adata_plot, layer_plot = prepare_for_de(adata, layer, log=apply_log)

    outdir = args.outdir or args.h5ad.parent
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or args.h5ad.stem

    categories = adata_plot.obs[groupby].cat.categories
    palette = allen_palette(categories)
    standard_scale = "var" if args.standard_scale else None

    custom_genes = load_gene_args(args.gene_list, args.genes or [])
    if custom_genes:
        present, missing = resolve_gene_list(adata_plot, custom_genes)
        if missing:
            print(f"Genes not in object: {', '.join(missing)}")
        if not present:
            raise ValueError("No requested genes found in adata.var_names")
        print(f"Dot plot for {len(present)} genes (no DE): {', '.join(present)}")
        var_names: list[str] | dict[str, list[str]] = present
        n_genes_y = len(present)
        out_suffix = "dotplot_genes"
    else:
        adata_de = subsample_for_de(
            adata_plot,
            groupby,
            args.subsample_per_group,
            args.subsample_seed,
        )
        _, layer_de = prepare_for_de(adata_de, layer, log=apply_log)

        print(f"Running rank_genes_groups (method={args.method}, layer={layer_de or 'X'})")
        sc.tl.rank_genes_groups(
            adata_de,
            groupby=groupby,
            method=args.method,
            use_raw=False,
            layer=layer_de,
            key=RANK_KEY,
            pts=True,
        )

        var_names = top_var_names_dict(adata_de, groupby, args.top_n, key=RANK_KEY)

        markers_path = outdir / f"{prefix}.rank_genes_groups.csv"
        markers_df = rank_genes_by_group(adata_de, groupby, key=RANK_KEY)
        markers_df.to_csv(markers_path, index=False)
        print(f"Wrote {markers_path}")

        n_genes_y = sum(len(g) for g in var_names.values())
        out_suffix = f"dotplot_top{args.top_n}"
        del adata_de
        gc.collect()

    fig_w = args.figwidth or max(10.0, 0.22 * n_groups + 4)
    fig_h = args.figheight or max(6.0, 0.28 * n_genes_y + 2)

    write_dotplot_figure(
        adata_plot,
        var_names=var_names,
        groupby=groupby,
        layer_plot=layer_plot,
        palette=palette,
        standard_scale=standard_scale,
        fig_w=fig_w,
        fig_h=fig_h,
        outdir=outdir,
        prefix=prefix,
        out_suffix=out_suffix,
    )


if __name__ == "__main__":
    main()
