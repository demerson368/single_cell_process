#!/usr/bin/env python
"""Build IFN-adjusted scRNA reference h5ads under Dan_Emerson_analysis merged folders.

Writes finalized references next to the source h5ad (off spatial_rabies results_*).
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
import warnings
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix, issparse

_REPO_ROOT = Path(__file__).resolve().parents[1]
_SCRIPTS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(_SCRIPTS_DIR))

from attach_umap_from_rds import maybe_attach_umap_for_reference
_DEBUG_LOG_PATHS = (
    Path(
        "/research/groups/mackgrp/home/demerson/spatial_rabies_cursor/.cursor/debug-a2b977.log"
    ),
    Path("/Volumes/groups/mackgrp/home/demerson/spatial_rabies_cursor/.cursor/debug-a2b977.log"),
)
DEFAULT_REF_ROOT = (
    "/research/groups/mackgrp/home/common/Analysis/seqData.Tuyu/"
    "RABV_scRNAseq_202507/Dan_Emerson_analysis"
)
DEFAULT_IFN_GENE_SET = _REPO_ROOT / "reference" / "ifn_alpha_mouse.txt"

NEURON_TYPES = ("GABA", "Glut" "OEC")
MARKER_GENES = ("Gad1", "Gad2", "Slc17a6", "Slc17a7")
MIN_IFN_GENES = 12


def agent_log(hypothesis_id: str, location: str, message: str, data: dict) -> None:
    """Append one NDJSON debug line for regress_out diagnosis."""
    # #region agent log
    payload = {
        "sessionId": "a2b977",
        "hypothesisId": hypothesis_id,
        "location": location,
        "message": message,
        "data": data,
        "timestamp": int(time.time() * 1000),
        "runId": data.get("runId", "pre-fix"),
    }
    line = json.dumps(payload, default=str) + "\n"
    for path in _DEBUG_LOG_PATHS:
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.open("a").write(line)
            return
        except OSError:
            continue
    # #endregion


def load_gene_set(path: Path) -> list[str]:
    import re

    text = path.read_text()
    genes = [g.strip() for g in re.split(r"[,\s]+", text) if g.strip() and not g.startswith("#")]
    seen: set[str] = set()
    ordered: list[str] = []
    for gene in genes:
        if gene not in seen:
            seen.add(gene)
            ordered.append(gene)
    return ordered


def build_gene_map(reference_genes: list[str], var_names: list[str]) -> dict[str, str]:
    lower_to_var = {v.lower(): v for v in var_names}
    gene_map: dict[str, str] = {}
    for gene in reference_genes:
        hit = lower_to_var.get(gene.lower())
        if hit is not None:
            gene_map[gene] = hit
    return gene_map


def ensure_raw_counts(adata, name: str = "adata"):
    if "counts" in adata.layers:
        adata.X = adata.layers["counts"].copy()
    elif adata.raw is not None:
        adata = adata.raw.to_adata()
    if issparse(adata.X):
        adata.X.data = np.round(adata.X.data).astype(np.int32)
        adata.X.eliminate_zeros()
    else:
        adata.X = np.round(adata.X).astype(np.int32)
    if adata.X.max() <= 20:
        raise ValueError(f"{name}: X does not look like raw counts")
    return adata


def clean_labels(adata, label_key: str, batch_key: str):
    lab = adata.obs[label_key].astype(str).str.strip()
    keep = ~lab.isin(["nan", "NaN", "None", ""]) & lab.notna()
    adata = adata[keep].copy()
    lab = adata.obs[label_key].astype(str).str.strip()
    vc = lab.value_counts()
    keep_types = vc[vc >= 5].index
    adata = adata[lab.isin(keep_types)].copy()
    adata.obs[label_key] = pd.Categorical(
        adata.obs[label_key].astype(str),
        categories=sorted(keep_types.astype(str)),
    )
    adata.obs[batch_key] = pd.Categorical(adata.obs[batch_key].astype(str))
    return adata


def resolve_ifn_gene_set(cli_path: str | None) -> Path:
    if cli_path:
        path = Path(cli_path)
        if path.is_file():
            return path
    if DEFAULT_IFN_GENE_SET.is_file():
        return DEFAULT_IFN_GENE_SET
    raise FileNotFoundError(f"IFN gene set not found. Tried {DEFAULT_IFN_GENE_SET}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ref_dir",
        type=str,
        required=True,
        help="Merged cohort folder under Dan_Emerson_analysis",
    )
    parser.add_argument(
        "--ref_root",
        type=str,
        default=DEFAULT_REF_ROOT,
        help="Root for relative --ref_dir",
    )
    parser.add_argument(
        "--source_h5ad",
        type=str,
        default="integrated_ref_rawcounts_with_labels.h5ad",
        help="Source reference h5ad basename in ref_dir",
    )
    parser.add_argument(
        "--variant",
        choices=("both", "regressed", "drop"),
        default="both",
    )
    parser.add_argument(
        "--ifn_gene_set",
        type=str,
        default=None,
        help=f"IFN gene list (default {DEFAULT_IFN_GENE_SET})",
    )
    parser.add_argument("--drop_quantile", type=float, default=0.75)
    parser.add_argument("--label_key", type=str, default="cell_type_post")
    parser.add_argument("--batch_key", type=str, default="batch")
    parser.add_argument("--min_ifn_genes", type=int, default=MIN_IFN_GENES)
    return parser.parse_args()


def resolve_ref_dir(ref_dir: str, ref_root: str) -> Path:
    path = Path(ref_dir)
    if not path.is_absolute():
        path = Path(ref_root) / path
    return path.resolve()


def git_revision() -> str | None:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(_REPO_ROOT),
            capture_output=True,
            text=True,
            check=True,
        )
        return out.stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None


def match_ifn_genes(adata, gene_set_path: Path, min_genes: int) -> tuple[list[str], list[str]]:
    reference_genes = load_gene_set(gene_set_path)
    gene_map = build_gene_map(reference_genes, adata.var_names.tolist())
    matched_in_matrix = list(dict.fromkeys(gene_map.values()))
    missing = [g for g in reference_genes if g not in gene_map]
    if len(matched_in_matrix) < min_genes:
        raise ValueError(
            f"Only {len(matched_in_matrix)} IFN genes matched (need >={min_genes}). "
            f"Gene set: {gene_set_path}"
        )
    return matched_in_matrix, missing


def score_ifn(adata, matched_genes: list[str]) -> None:
    sc.tl.score_genes(adata, gene_list=matched_genes, score_name="ifn_score", use_raw=False)


def write_ifn_qc(adata, qc_dir: Path, matched: list[str], missing: list[str]) -> None:
    qc_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"gene": matched}).to_csv(qc_dir / "ifn_genes_matched.txt", index=False)
    pd.DataFrame({"gene": missing}).to_csv(qc_dir / "ifn_genes_missing.txt", index=False)
    summary = (
        adata.obs.groupby("cell_type_post", observed=True)["ifn_score"]
        .agg(["count", "mean", "median", "std"])
        .reset_index()
    )
    summary.to_csv(qc_dir / "ifn_score_by_cell_type.csv", index=False)
    fig, ax = plt.subplots(figsize=(10, 5))
    adata.obs.boxplot(column="ifn_score", by="cell_type_post", ax=ax, rot=90)
    ax.set_title("IFN score by cell_type_post")
    fig.suptitle("")
    fig.tight_layout()
    fig.savefig(qc_dir / "ifn_score_by_cell_type.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def marker_summary(adata, label_key: str) -> pd.DataFrame:
    rows = []
    for gene in MARKER_GENES:
        if gene not in adata.var_names:
            continue
        x = adata[:, gene].X
        if issparse(x):
            vals = np.asarray(x.todense()).ravel()
        else:
            vals = np.asarray(x).ravel()
        for ct in adata.obs[label_key].astype(str).unique():
            mask = adata.obs[label_key].astype(str) == ct
            rows.append(
                {
                    "gene": gene,
                    "cell_type": ct,
                    "mean": float(vals[mask].mean()),
                    "n_cells": int(mask.sum()),
                }
            )
    return pd.DataFrame(rows)


def pseudo_counts_from_regression(
    raw_counts: np.ndarray | csr_matrix,
    orig_log: np.ndarray,
    reg_log: np.ndarray,
) -> csr_matrix:
    if issparse(raw_counts):
        raw_dense = raw_counts.toarray()
    else:
        raw_dense = np.asarray(raw_counts)
    ratio = np.exp(reg_log - orig_log)
    ratio = np.clip(ratio, 0.0, None)
    pseudo = np.round(raw_dense * ratio).astype(np.int32)
    pseudo = np.maximum(pseudo, 0)
    return csr_matrix(pseudo)


def regression_keys_numeric(adata, batch_key: str) -> list[str]:
    """Build numeric regressors for scanpy regress_out (avoids string batch columns)."""
    adata.obs["ifn_score"] = pd.to_numeric(adata.obs["ifn_score"], errors="coerce").astype(
        np.float64
    )
    if adata.obs["ifn_score"].isna().any():
        adata.obs["ifn_score"] = adata.obs["ifn_score"].fillna(
            float(adata.obs["ifn_score"].median())
        )
    batch = adata.obs[batch_key]
    if not isinstance(batch.dtype, pd.CategoricalDtype):
        adata.obs[batch_key] = batch.astype(str).astype("category")
        batch = adata.obs[batch_key]
    adata.obs["_batch_code"] = batch.cat.codes.astype(np.float64)
    return ["ifn_score", "_batch_code"]


def write_reference_h5ad(adata: sc.AnnData, path: Path) -> None:
    """Write AnnData; log uns types and confirm success (h5ad-safe uns only)."""
    # #region agent log
    uns_types = {k: type(v).__name__ for k, v in adata.uns.items()}
    if "neuron_ifn_drop" in adata.uns:
        report_val = adata.uns["neuron_ifn_drop"].get("report")
        uns_types["neuron_ifn_drop.report_type"] = type(report_val).__name__
    agent_log(
        "H-F",
        "write_reference_h5ad:pre",
        "uns summary before write",
        {"path": str(path), "uns_types": uns_types},
    )
    # #endregion
    adata.write(path)
    # #region agent log
    agent_log(
        "H-F",
        "write_reference_h5ad:ok",
        "h5ad write completed",
        {"path": str(path), "n_obs": int(adata.n_obs), "n_vars": int(adata.n_vars)},
    )
    # #endregion


def build_ifn_regressed(
    adata_base,
    batch_key: str,
) -> sc.AnnData:
    adata = adata_base.copy()
    adata.layers["counts_raw"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    if issparse(adata.X):
        orig_log = adata.X.toarray()
    else:
        orig_log = np.asarray(adata.X, dtype=float)
    adata.layers["log1p_orig"] = orig_log
    # #region agent log
    agent_log(
        "H-A",
        "build_ifn_regressed:pre_regress",
        "obs dtypes before regress_out",
        {
            "ifn_score_dtype": str(adata.obs["ifn_score"].dtype),
            "batch_dtype": str(adata.obs[batch_key].dtype),
            "batch_is_categorical": isinstance(
                adata.obs[batch_key].dtype, pd.CategoricalDtype
            ),
            "n_obs": int(adata.n_obs),
            "scanpy": sc.__version__,
        },
    )
    # #endregion
    reg_keys = regression_keys_numeric(adata, batch_key)
    # #region agent log
    agent_log(
        "H-E",
        "build_ifn_regressed:reg_keys",
        "numeric regression keys",
        {
            "reg_keys": reg_keys,
            "_batch_code_dtype": str(adata.obs["_batch_code"].dtype),
            "_batch_code_n_unique": int(adata.obs["_batch_code"].nunique()),
        },
    )
    # #endregion
    sc.pp.regress_out(adata, keys=reg_keys)
    # #region agent log
    agent_log(
        "H-E",
        "build_ifn_regressed:post_regress",
        "regress_out completed",
        {"n_vars": int(adata.n_vars)},
    )
    # #endregion
    if issparse(adata.X):
        reg_log = adata.X.toarray()
    else:
        reg_log = np.asarray(adata.X, dtype=float)
    pseudo = pseudo_counts_from_regression(adata.layers["counts_raw"], orig_log, reg_log)
    out = adata_base.copy()
    out.X = pseudo
    out.layers["counts_raw"] = adata_base.layers["counts_raw"].copy()
    out.uns["ifn_regression"] = {
        "method": "scanpy_regress_out_ifn_score_and_batch_code",
        "keys_regressed": reg_keys,
        "batch_key_source": batch_key,
        "pseudo_counts": "round(counts_raw * exp(reg_log - orig_log))",
    }
    return out


def build_neuron_ifn_drop(
    adata_base,
    label_key: str,
    drop_quantile: float,
) -> tuple[sc.AnnData, pd.DataFrame]:
    obs = adata_base.obs.copy()
    drop_mask = pd.Series(False, index=obs.index)
    report_rows = []
    for ct in NEURON_TYPES:
        in_class = obs[label_key].astype(str) == ct
        n_class = int(in_class.sum())
        if n_class == 0:
            continue
        scores = obs.loc[in_class, "ifn_score"].astype(float)
        thresh = float(scores.quantile(drop_quantile))
        drop = in_class & (obs["ifn_score"] >= thresh)
        drop_mask |= drop
        report_rows.append(
            {
                "cell_type": ct,
                "n_before": n_class,
                "threshold": thresh,
                "n_dropped": int(drop.sum()),
                "n_kept": int((in_class & ~drop).sum()),
                "drop_quantile": drop_quantile,
            }
        )
    report = pd.DataFrame(report_rows)
    kept = adata_base[~drop_mask.values].copy()
    kept = clean_labels(kept, label_key, "batch")
    kept.X = kept.layers["counts_raw"].copy()
    # h5py cannot store list-of-dicts in uns; full table is in neuron_ifn_drop_report.csv
    kept.uns["neuron_ifn_drop"] = {
        "neuron_types": list(NEURON_TYPES),
        "drop_quantile_within_class": float(drop_quantile),
        "report_json": json.dumps(report.to_dict(orient="records")),
    }
    return kept, report


def update_manifest(ref_dir: Path, entry: dict) -> None:
    manifest_path = ref_dir / "ref_manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
    else:
        manifest = {"ref_dir": str(ref_dir), "builds": []}
    manifest["builds"].append(entry)
    manifest["updated_at"] = datetime.now(timezone.utc).isoformat()
    manifest_path.write_text(json.dumps(manifest, indent=2))


def main() -> None:
    args = parse_args()
    ref_dir = resolve_ref_dir(args.ref_dir, args.ref_root)
    source_path = ref_dir / args.source_h5ad
    if not source_path.is_file():
        raise FileNotFoundError(source_path)

    qc_dir = ref_dir / "ifn_ref_build_qc"
    stem = source_path.stem
    gene_set_path = resolve_ifn_gene_set(args.ifn_gene_set)

    print(f"Loading {source_path}")
    adata = sc.read_h5ad(source_path)
    if adata.var_names.duplicated().any():
        adata.var_names_make_unique()
    adata = ensure_raw_counts(adata, "reference")
    adata = clean_labels(adata, args.label_key, args.batch_key)
    adata.layers["counts_raw"] = adata.X.copy()
    adata = maybe_attach_umap_for_reference(adata, ref_dir)

    matched, missing = match_ifn_genes(adata, gene_set_path, args.min_ifn_genes)
    adata_norm = adata.copy()
    sc.pp.normalize_total(adata_norm, target_sum=1e4)
    sc.pp.log1p(adata_norm)
    score_ifn(adata_norm, matched)
    adata.obs["ifn_score"] = adata_norm.obs["ifn_score"].values
    write_ifn_qc(adata, qc_dir, matched, missing)
    marker_summary(adata, args.label_key).to_csv(qc_dir / "marker_means_source.csv", index=False)

    build_meta = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "source_h5ad": str(source_path),
        "ifn_gene_set": str(gene_set_path),
        "ifn_genes_matched": len(matched),
        "git_revision": git_revision(),
        "label_key": args.label_key,
        "batch_key": args.batch_key,
        "n_cells_source": int(adata.n_obs),
        "cell_type_counts_source": adata.obs[args.label_key]
        .astype(str)
        .value_counts()
        .to_dict(),
    }

    outputs: list[str] = []

    if args.variant in ("both", "regressed"):
        regressed = build_ifn_regressed(adata, args.batch_key)
        out_path = ref_dir / f"{stem}_ifn_regressed.h5ad"
        write_reference_h5ad(regressed, out_path)
        outputs.append(str(out_path))
        marker_summary(regressed, args.label_key).to_csv(
            qc_dir / "marker_means_ifn_regressed.csv", index=False
        )
        print(f"Wrote {out_path}")

    if args.variant in ("both", "drop"):
        dropped, report = build_neuron_ifn_drop(adata, args.label_key, args.drop_quantile)
        report.to_csv(qc_dir / "neuron_ifn_drop_report.csv", index=False)
        out_path = ref_dir / f"{stem}_neuron_ifn_drop.h5ad"
        write_reference_h5ad(dropped, out_path)
        outputs.append(str(out_path))
        marker_summary(dropped, args.label_key).to_csv(
            qc_dir / "marker_means_neuron_ifn_drop.csv", index=False
        )
        build_meta["neuron_ifn_drop"] = report.to_dict(orient="records")
        build_meta["n_cells_neuron_ifn_drop"] = int(dropped.n_obs)
        build_meta["cell_type_counts_neuron_ifn_drop"] = (
            dropped.obs[args.label_key].astype(str).value_counts().to_dict()
        )
        print(f"Wrote {out_path}")

    build_meta["variant"] = args.variant
    build_meta["outputs"] = outputs
    update_manifest(ref_dir, build_meta)
    print(f"Updated {ref_dir / 'ref_manifest.json'}")


if __name__ == "__main__":
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=FutureWarning)
        main()
