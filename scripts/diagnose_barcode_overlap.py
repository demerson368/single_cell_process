#!/usr/bin/env python3
"""Report barcode overlap between a target h5ad and a UMAP embedding source (CSV or h5ad)."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import scanpy as sc

from attach_umap_from_rds import align_umap_to_targets, canonical_barcode, load_umap_csv


def index_set(names) -> set[str]:
    return set(pd.Index(names).astype(str))


def canonical_set(names) -> set[str]:
    return {canonical_barcode(n) for n in names}


def load_source_index(path: Path) -> pd.Index:
    path = Path(path)
    if path.suffix.lower() == ".csv":
        return load_umap_csv(path).index
    src = sc.read_h5ad(path, backed="r")
    try:
        return src.obs_names.astype(str)
    finally:
        if getattr(src, "file", None) is not None:
            src.file.close()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h5ad", type=Path, required=True, help="Target AnnData to plot")
    parser.add_argument(
        "--umap-source",
        type=Path,
        required=True,
        help="UMAP embeddings CSV or h5ad with obs index",
    )
    args = parser.parse_args()

    adata = sc.read_h5ad(args.h5ad, backed="r")
    try:
        target = adata.obs_names.astype(str)
    finally:
        if getattr(adata, "file", None) is not None:
            adata.file.close()

    source = load_source_index(args.umap_source)
    target_set = index_set(target)
    source_set = index_set(source)
    target_canon = canonical_set(target)
    source_canon = canonical_set(source)

    exact = len(target_set & source_set)
    canon = len(target_canon & source_canon)

    print(f"Target cells: {len(target)}")
    print(f"Source cells: {len(source)}")
    print(f"Exact barcode overlap: {exact} ({100 * exact / len(target):.1f}% of target)")
    print(f"Canonical overlap: {canon} ({100 * canon / len(target):.1f}% of target)")

    if args.umap_source.suffix.lower() == ".csv":
        umap_df = load_umap_csv(args.umap_source)
        aligned, match_mode = align_umap_to_targets(umap_df, target)
        n_kept = int((~aligned.isna().any(axis=1)).sum())
        print(
            f"Expected cells kept after UMAP inner join (attach_umap_from_csv): "
            f"{n_kept} / {len(target)} ({match_mode})"
        )

    print(f"Example target barcodes: {list(target[:3])}")
    print(f"Example source barcodes: {list(source[:3])}")

    if exact == 0 and canon == 0:
        print(
            "\nNo overlap — wrong UMAP donor or different cell universe. "
            "For IFN reference h5ads, export UMAP from the broad SCT integrated .rds "
            "and verify intersect(colnames(ref), colnames(broad)) in R."
        )


if __name__ == "__main__":
    main()
