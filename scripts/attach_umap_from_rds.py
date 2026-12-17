#!/usr/bin/env python3
"""Attach UMAP coordinates onto an AnnData object by cell barcode.

Sources:
  - Pre-exported .umap_embeddings.csv (--umap-csv)
  - Seurat .rds with umap reduction (--rds; uses cached CSV when present)
  - Integrated .h5ad with obsm['X_umap'] (--umap-from-h5ad)
"""

from __future__ import annotations

import argparse
import re
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

SCRIPT_DIR = Path(__file__).resolve().parent
EXTRACT_R = SCRIPT_DIR / "extract_umap_from_rds.R"


def umap_cache_csv(rds_path: Path, reduction: str = "umap") -> Path:
    return rds_path.with_name(f"{rds_path.stem}.{reduction}_embeddings.csv")


def export_reduction_csv(rds_path: Path, out_csv: Path, reduction: str = "umap") -> None:
    if not EXTRACT_R.is_file():
        raise FileNotFoundError(f"Missing R script: {EXTRACT_R}")
    result = subprocess.run(
        ["Rscript", str(EXTRACT_R), str(rds_path), str(out_csv), reduction],
        capture_output=True,
        text=True,
    )
    if result.stdout:
        print(result.stdout.rstrip())
    if result.returncode != 0:
        hint = ""
        if result.returncode == -9:
            hint = (
                "\n(R exit -9: process killed, often out-of-memory loading the .rds. "
                "Pre-build cache with high memory: bsub -R \"rusage[mem=64000]\" "
                f"Rscript {EXTRACT_R} <broad_SCT.rds> <cache.csv>)\n"
            )
        raise RuntimeError(
            f"R UMAP export failed (exit {result.returncode}):\n{result.stderr}{hint}"
        )


def load_umap_csv(csv_path: Path) -> pd.DataFrame:
    umap_df = pd.read_csv(csv_path, index_col=0)
    umap_df.index = umap_df.index.astype(str)
    return umap_df


def canonical_barcode(cell_id: str) -> str:
    """10x core ID for matching sample prefixes and Seurat duplicate suffixes (_1)."""
    cell_id = str(cell_id).strip()
    # First 16mer-digits token: D85_GFP_AAAC...-1 and AAAC...-1_1 both -> AAAC...-1
    match = re.search(r"([ACGT]{16}-\d+)", cell_id, flags=re.IGNORECASE)
    if match:
        return match.group(1).upper()
    match = re.search(r"([ACGT]{16})_(\d+)", cell_id, flags=re.IGNORECASE)
    if match:
        return f"{match.group(1).upper()}-{match.group(2)}"
    return cell_id



def barcode_overlap_report(target_index: pd.Index, source_index: pd.Index) -> dict[str, int]:
    target_str = pd.Index(target_index.astype(str))
    source_str = pd.Index(source_index.astype(str))
    exact = len(set(target_str) & set(source_str))
    target_canon = {canonical_barcode(t) for t in target_str}
    source_canon = {canonical_barcode(s) for s in source_str}
    canon = len(target_canon & source_canon)
    return {
        "n_target": len(target_str),
        "n_source": len(source_str),
        "exact_overlap": exact,
        "canonical_overlap": canon,
    }


def print_overlap_diagnostics(target_index: pd.Index, source_index: pd.Index, source: str) -> None:
    stats = barcode_overlap_report(target_index, source_index)
    print(
        f"UMAP overlap preflight ({source}): "
        f"target={stats['n_target']}, source={stats['n_source']}, "
        f"exact={stats['exact_overlap']}, canonical={stats['canonical_overlap']}"
    )
    if stats["exact_overlap"] == 0 and stats["canonical_overlap"] == 0:
        target_str = pd.Index(target_index.astype(str))
        source_str = pd.Index(source_index.astype(str))
        print(f"  Example target barcodes: {list(target_str[:3])}")
        print(f"  Example source barcodes: {list(source_str[:3])}")
        print(
            "  Hint: reference raw-counts objects often need UMAP from the broad SCT "
            "integrated .rds (not integrated_ref_rawcounts_with_labels.rds). "
            "Run scripts/diagnose_barcode_overlap.py for details."
        )


def align_umap_to_targets(umap_df: pd.DataFrame, target_index: pd.Index) -> tuple[pd.DataFrame, str]:
    print_overlap_diagnostics(target_index, umap_df.index, "before align")
    target_str = pd.Index(target_index.astype(str))
    aligned = umap_df.reindex(target_str)
    if not aligned.isna().any().any():
        return aligned, "exact barcode"

    umap_by_canon = umap_df.copy()
    umap_by_canon.index = [canonical_barcode(i) for i in umap_df.index]
    if umap_by_canon.index.duplicated().any():
        n_dup = int(umap_by_canon.index.duplicated().sum())
        print(f"Warning: {n_dup} duplicate canonical barcodes in UMAP source; keeping first")
        umap_by_canon = umap_by_canon[~umap_by_canon.index.duplicated(keep="first")]

    target_canon = [canonical_barcode(t) for t in target_str]
    aligned = umap_by_canon.reindex(target_canon)
    aligned.index = target_str
    return aligned, "canonical 10x barcode suffix"


def _attach_aligned(
    adata: sc.AnnData,
    umap_df: pd.DataFrame,
    *,
    source: str,
    obsm_key: str = "X_umap",
    inner_join: bool = True,
) -> sc.AnnData:
    target_index = adata.obs_names.astype(str)
    n_h5ad_before = adata.n_obs
    aligned, match_mode = align_umap_to_targets(umap_df, target_index)
    missing_mask = aligned.isna().any(axis=1)
    if missing_mask.any():
        n_missing = int(missing_mask.sum())
        missing = target_index[missing_mask.to_numpy()]
        examples = missing[:5].tolist()
        if inner_join:
            print(
                f"UMAP inner join: dropping {n_missing} / {n_h5ad_before} h5ad cells "
                f"without a match in UMAP source (e.g. {examples})"
            )
            keep = ~missing_mask.to_numpy()
            adata = adata[keep].copy()
            aligned = aligned.loc[~missing_mask]
        else:
            print_overlap_diagnostics(target_index, umap_df.index, source)
            raise ValueError(
                f"{n_missing} / {n_h5ad_before} h5ad cells missing from "
                f"{source} UMAP after {match_mode} matching (e.g. {examples})"
            )

    n_kept = adata.n_obs
    n_dropped = n_h5ad_before - n_kept
    print(
        f"UMAP join: kept {n_kept} / {n_h5ad_before} h5ad cells ({match_mode}); "
        f"dropped {n_dropped} without UMAP match"
    )

    adata.obsm[obsm_key] = aligned.to_numpy()
    print(
        f"Attached UMAP from {source} to adata.obsm['{obsm_key}']: "
        f"{adata.n_obs} cells x {aligned.shape[1]} dimensions"
    )
    return adata


def attach_umap_from_csv(
    adata: sc.AnnData,
    csv_path: Path,
    *,
    obsm_key: str = "X_umap",
    inner_join: bool = True,
) -> sc.AnnData:
    csv_path = Path(csv_path)
    if not csv_path.is_file():
        raise FileNotFoundError(csv_path)
    umap_df = load_umap_csv(csv_path)
    return _attach_aligned(
        adata,
        umap_df,
        source=str(csv_path),
        obsm_key=obsm_key,
        inner_join=inner_join,
    )


def attach_umap_from_h5ad(
    adata: sc.AnnData,
    umap_h5ad: Path,
    *,
    obsm_key: str = "X_umap",
    inner_join: bool = True,
) -> sc.AnnData:
    """Copy X_umap from another h5ad, aligned by obs index (backed read)."""
    umap_h5ad = Path(umap_h5ad)
    if not umap_h5ad.is_file():
        raise FileNotFoundError(umap_h5ad)

    src = sc.read_h5ad(umap_h5ad, backed="r")
    try:
        if obsm_key not in src.obsm:
            sibling_rds = umap_h5ad.with_suffix(".rds")
            raise KeyError(
                f"{umap_h5ad} has no obsm['{obsm_key}']. "
                f"Reference h5ad exports often lack UMAP. Use --umap-rds on the broad "
                f"SCT integrated .rds (or --umap-csv from extract_umap_from_rds.R). "
                f"Sibling RDS (may also lack umap): {sibling_rds}"
            )
        umap_df = pd.DataFrame(
            np.asarray(src.obsm[obsm_key]),
            index=src.obs_names.astype(str),
        )
    finally:
        if getattr(src, "file", None) is not None:
            src.file.close()

    return _attach_aligned(
        adata,
        umap_df,
        source=str(umap_h5ad),
        obsm_key=obsm_key,
        inner_join=inner_join,
    )


def attach_umap_from_rds(
    adata: sc.AnnData,
    rds_path: Path,
    *,
    reduction: str = "umap",
    obsm_key: str = "X_umap",
    inner_join: bool = True,
) -> sc.AnnData:
    """Fill adata.obsm[obsm_key] from Seurat Embeddings, aligned to adata.obs_names."""
    rds_path = Path(rds_path)
    if not rds_path.is_file():
        raise FileNotFoundError(rds_path)

    cache = umap_cache_csv(rds_path, reduction)
    if cache.is_file() and cache.stat().st_mtime >= rds_path.stat().st_mtime:
        print(f"Using cached UMAP CSV: {cache}")
        umap_df = load_umap_csv(cache)
    else:
        print(f"Exporting '{reduction}' from RDS (may require substantial RAM)...")
        export_reduction_csv(rds_path, cache, reduction=reduction)
        umap_df = load_umap_csv(cache)
        print(f"Wrote cache: {cache}")

    return _attach_aligned(
        adata,
        umap_df,
        source=f"RDS '{reduction}' ({rds_path.name})",
        obsm_key=obsm_key,
    )


def find_umap_cache_in_dir(ref_dir: Path) -> Path | None:
    """Prefer broad SCT integrated umap cache in cohort folder."""
    ref_dir = Path(ref_dir)
    candidates = sorted(ref_dir.glob("*SCT_update.umap_embeddings.csv"))
    if candidates:
        return candidates[0]
    any_csv = sorted(ref_dir.glob("*.umap_embeddings.csv"))
    return any_csv[0] if any_csv else None


def maybe_attach_umap_for_reference(adata: sc.AnnData, ref_dir: Path) -> sc.AnnData:
    if "X_umap" in adata.obsm:
        return adata
    cache = find_umap_cache_in_dir(ref_dir)
    if cache is not None:
        print(f"Attaching UMAP from cache {cache}")
        return attach_umap_from_csv(adata, cache)
    return adata


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", type=Path, required=True, help="Input AnnData .h5ad")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--rds", type=Path, help="Seurat .rds with umap reduction")
    source.add_argument("--umap-csv", type=Path, help="Pre-exported UMAP embeddings CSV")
    source.add_argument(
        "--umap-from-h5ad",
        type=Path,
        help="Integrated h5ad with obsm X_umap (same barcodes as --h5ad)",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Output h5ad (default: <stem>_with_umap.h5ad beside input)",
    )
    parser.add_argument(
        "--in-place",
        action="store_true",
        help="Overwrite --h5ad instead of writing a new file",
    )
    parser.add_argument("--reduction", default="umap", help="Seurat reduction name (default: umap)")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    adata = sc.read_h5ad(args.h5ad)
    if args.umap_csv is not None:
        attach_umap_from_csv(adata, args.umap_csv)
    elif args.umap_from_h5ad is not None:
        attach_umap_from_h5ad(adata, args.umap_from_h5ad)
    else:
        attach_umap_from_rds(adata, args.rds, reduction=args.reduction)

    if args.in_place:
        out_path = args.h5ad
    elif args.out is not None:
        out_path = args.out
    else:
        out_path = args.h5ad.with_name(f"{args.h5ad.stem}_with_umap.h5ad")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out_path)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
