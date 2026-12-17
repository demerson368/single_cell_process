#!/usr/bin/env python3
"""Plot cNMF consensus usages on existing UMAP and summarize by cell type.

Example:
  conda activate scrna45
  python scripts/plot_cnmf_usage.py \\
    --h5ad /path/integrated.h5ad \\
    --cnmf-dir /path/cnmf_split_gaba_glut/rabv_split_gaba_glut_v1 \\
    --run-name rabv_split_gaba_glut_v1 \\
    --K 10
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Visualize cNMF usage on integrated h5ad UMAP.")
    parser.add_argument("--h5ad", type=Path, required=True)
    parser.add_argument(
        "--cnmf-dir",
        type=Path,
        required=True,
        help="Directory containing cNMF outputs (often <out>/<run_name>)",
    )
    parser.add_argument("--run-name", type=str, required=True, help="cNMF --name prefix")
    parser.add_argument("--K", type=int, required=True, help="Number of consensus programs")
    parser.add_argument(
        "--density-threshold",
        type=float,
        default=0.01,
        help="Must match consensus run (default: 0.01)",
    )
    parser.add_argument("--cell-type-col", default="cell_type")
    parser.add_argument("--outdir", type=Path, default=None)
    parser.add_argument("--top-programs", type=int, default=12, help="UMAP panels for top-variance programs")
    parser.add_argument("--gene-list-fusion", type=Path, default=None)
    parser.add_argument("--gene-list-ifn", type=Path, default=None)
    parser.add_argument("--layer", default=None, help="Expression layer for signature scoring")
    return parser.parse_args()


def dt_slug(threshold: float) -> str:
    return str(threshold).replace(".", "_")


def find_usage_file(cnmf_dir: Path, run_name: str, k: int, dt: float) -> Path:
    pattern = f"{run_name}.usages.k_{k}.dt_{dt_slug(dt)}*.consensus.txt"
    matches = sorted(cnmf_dir.glob(pattern))
    if not matches:
        matches = sorted(cnmf_dir.glob(f"{run_name}.usages.k_{k}*.consensus.txt"))
    if not matches:
        raise FileNotFoundError(f"No usage file matching {pattern} in {cnmf_dir}")
    return matches[-1]


def find_spectra_file(cnmf_dir: Path, run_name: str, k: int, dt: float) -> Path | None:
    pattern = f"{run_name}.gene_spectra_score.k_{k}.dt_{dt_slug(dt)}*.txt"
    matches = sorted(cnmf_dir.glob(pattern))
    return matches[-1] if matches else None


def load_genes(path: Path) -> list[str]:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        return pd.read_excel(path).iloc[:, 0].dropna().astype(str).tolist()
    return [ln.strip() for ln in path.read_text().splitlines() if ln.strip()]


def find_gene(gene: str, var_names: pd.Index) -> str | None:
    candidates = [gene]
    if gene.isupper() and len(gene) > 1:
        candidates.append(gene[0] + gene[1:].lower())
    for name in candidates:
        if name in var_names:
            return name
    return None


def resolve_gene_list(adata: sc.AnnData, genes: list[str]) -> list[str]:
    present = []
    for g in genes:
        m = find_gene(g, adata.var_names)
        if m and m not in present:
            present.append(m)
    return present


def score_gene_set(adata: sc.AnnData, genes: list[str], score_name: str, layer: str | None) -> None:
    adata_score = adata.copy()
    if layer is not None:
        adata_score.X = adata_score.layers[layer].copy()
    if not np.issubdtype(adata_score.X.dtype, np.floating):
        sc.pp.normalize_total(adata_score, target_sum=1e4)
        sc.pp.log1p(adata_score)
    sc.tl.score_genes(adata_score, gene_list=genes, score_name=score_name, use_raw=False)
    adata.obs[score_name] = adata_score.obs[score_name].astype(float)


def normalize_usage(usage: pd.DataFrame) -> pd.DataFrame:
    arr = usage.to_numpy(dtype=float)
    row_sums = arr.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1.0
    return pd.DataFrame(arr / row_sums, index=usage.index, columns=usage.columns)


def top_genes_per_program(spectra_path: Path, n_top: int = 50) -> pd.DataFrame:
    spectra = pd.read_csv(spectra_path, sep="\t", index_col=0)
    rows = []
    for prog in spectra.columns:
        ordered = spectra[prog].sort_values(ascending=False).head(n_top)
        for rank, (gene, score) in enumerate(ordered.items(), start=1):
            rows.append({"program": prog, "rank": rank, "gene": gene, "spectra_score": float(score)})
    return pd.DataFrame(rows)


def plot_usage_umaps(
    adata: sc.AnnData,
    usage_norm: pd.DataFrame,
    programs: list[str],
    outdir: Path,
    prefix: str,
) -> None:
    umap = adata.obsm["X_umap"]
    for prog in programs:
        col = f"cnmf_{prog}"
        if col not in adata.obs.columns:
            continue
        vals = adata.obs[col].to_numpy()
        fig, ax = plt.subplots(figsize=(8, 7))
        sc_plot = ax.scatter(
            umap[:, 0],
            umap[:, 1],
            c=vals,
            s=1,
            cmap="viridis",
            linewidths=0,
            rasterized=True,
        )
        fig.colorbar(sc_plot, ax=ax, label=col, shrink=0.8)
        ax.set_title(col)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        ax.set_xticks([])
        ax.set_yticks([])
        slug = re.sub(r"[^A-Za-z0-9]+", "_", prog).strip("_")
        fig.savefig(outdir / f"{prefix}_umap_{slug}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)


def main() -> None:
    import os

    os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib")
    sc.settings.set_figure_params(dpi=120, facecolor="white")

    args = parse_args()
    outdir = args.outdir or args.cnmf_dir
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = f"{args.run_name}_K{args.K}"

    usage_path = find_usage_file(args.cnmf_dir, args.run_name, args.K, args.density_threshold)
    usage_raw = pd.read_csv(usage_path, sep="\t", index_col=0)
    usage_norm = normalize_usage(usage_raw)
    usage_norm.columns = [str(c) for c in usage_norm.columns]

    adata = sc.read_h5ad(args.h5ad)
    if "X_umap" not in adata.obsm:
        raise KeyError("adata.obsm['X_umap'] required")

    common = adata.obs_names.intersection(usage_norm.index)
    if len(common) == 0:
        raise ValueError("No overlapping barcodes between h5ad and cNMF usage file")
    if len(common) < len(usage_norm.index) * 0.9:
        print(f"Warning: only {len(common)} / {len(usage_norm)} usage barcodes match h5ad")

    for col in usage_norm.columns:
        adata.obs[f"cnmf_{col}"] = np.nan
        adata.obs.loc[common, f"cnmf_{col}"] = usage_norm.loc[common, col].values

    if args.cell_type_col in adata.obs.columns:
        means_df = usage_norm.loc[common].copy()
        means_df[args.cell_type_col] = adata.obs.loc[common, args.cell_type_col].astype(str).values
        means = means_df.groupby(args.cell_type_col, observed=True).mean(numeric_only=True)
        means_path = outdir / f"{prefix}_mean_usage_by_{args.cell_type_col}.tsv"
        means.to_csv(means_path, sep="\t")
        print(f"Wrote {means_path}")
    else:
        print(f"Skipping cell-type means: missing obs['{args.cell_type_col}']")

    variances = usage_norm.loc[common].var(axis=0).sort_values(ascending=False)
    top_progs = [str(p) for p in variances.head(args.top_programs).index]
    plot_usage_umaps(adata, usage_norm, top_progs, outdir, prefix)

    spectra_path = find_spectra_file(args.cnmf_dir, args.run_name, args.K, args.density_threshold)
    if spectra_path:
        top_genes = top_genes_per_program(spectra_path)
        top_path = outdir / f"{prefix}_top_genes_per_program.tsv"
        top_genes.to_csv(top_path, sep="\t", index=False)
        print(f"Wrote {top_path}")

    repo = SCRIPT_DIR.parent
    fusion_path = args.gene_list_fusion or (
        repo / "ependymoma_reference/93_core_gene_set_commonly_upregulated_in_human_and_mouse_C11orf95_RELAFUS1_driven_ependymoma.xlsx"
    )
    ifn_path = args.gene_list_ifn or (repo / "reference/ifn_alpha_mouse.txt")

    corr_rows = []
    for label, gpath in (("fusion93", fusion_path), ("ifn_alpha", ifn_path)):
        if not gpath.exists():
            continue
        genes = resolve_gene_list(adata, load_genes(gpath))
        if len(genes) < 2:
            print(f"Skipping {label}: too few genes in object")
            continue
        score_name = f"score_{label}"
        score_gene_set(adata, genes, score_name, args.layer)
        score_vals = adata.obs.loc[common, score_name].astype(float)
        for prog in usage_norm.columns:
            uvals = usage_norm.loc[common, prog]
            rho, pval = stats.spearmanr(uvals, score_vals)
            corr_rows.append(
                {
                    "program": prog,
                    "signature": label,
                    "spearman_rho": rho,
                    "p_value": pval,
                }
            )
    if corr_rows:
        corr_df = pd.DataFrame(corr_rows)
        corr_path = outdir / f"{prefix}_usage_signature_spearman.tsv"
        corr_df.to_csv(corr_path, sep="\t", index=False)
        print(f"Wrote {corr_path}")


if __name__ == "__main__":
    main()