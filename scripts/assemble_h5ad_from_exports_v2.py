import subprocess
import scipy.io
import scipy.sparse as sp
import anndata as ad
import pandas as pd
import numpy as np
import os
import argparse
import uuid
from pathlib import Path

def main():

    """
        update assemble_h5ad_from_exports.py to include runid random id to intermediates before deletion
    
    """

    parser = argparse.ArgumentParser()
    parser.add_argument('rds_file')
    args = parser.parse_args()

    rds_file = args.rds_file

    # Generate unique run ID to avoid conflicts with concurrent runs
    run_id = str(uuid.uuid4())[:8]
    print(f"Run ID: {run_id}")

    # Define temp files with unique prefix
    def tmp(name):
        return f"{run_id}_{name}"

    f_counts   = tmp("temp_counts.mtx")
    f_genes    = tmp("temp_genes.txt")
    f_barcodes = tmp("temp_barcodes.txt")
    f_metadata = tmp("temp_metadata.csv")
    f_umap     = tmp("temp_umap.csv")
    f_pca      = tmp("temp_pca.csv")
    f_sct      = tmp("temp_sct_data.mtx")

    temp_files = [f_counts, f_genes, f_barcodes, f_metadata, f_umap, f_pca, f_sct]

    def cleanup():
        for f in temp_files:
            if os.path.exists(f):
                os.remove(f)
                print(f"Removed: {f}")

    script_dir = Path(__file__).resolve().parent
    extract_r = script_dir / "extract_seurat_data_v2.R"
    if not extract_r.is_file():
        extract_r = Path("/research/groups/mackgrp/home/demerson/rabies/extract_seurat_data_v2.R")
    if not extract_r.is_file():
        extract_r = Path("/Volumes/groups/mackgrp/home/demerson/rabies/extract_seurat_data_v2.R")

    try:
        result = subprocess.run(
            ["Rscript", str(extract_r), rds_file, run_id],
            capture_output=True,
            text=True,
        )

        if result.stdout:
            print(result.stdout.rstrip())
        if result.stderr:
            print(result.stderr.rstrip())
        if result.returncode != 0:
            print("R script failed with error:")
            print(result.stderr)
            raise RuntimeError("R export failed — fix R errors before proceeding")
        else:
            print("Seurat obj extraction successful.")

        counts   = scipy.io.mmread(f_counts).T.tocsr()
        genes    = pd.read_csv(f_genes,    header=None)[0].tolist()
        barcodes = pd.read_csv(f_barcodes, header=None)[0].tolist()
        meta     = pd.read_csv(f_metadata, index_col=0, low_memory=False)

        # Handle duplicate gene names
        seen = {}
        unique_genes = []
        for g in genes:
            if g in seen:
                seen[g] += 1
                unique_genes.append(f"{g}.{seen[g]}")
            else:
                seen[g] = 0
                unique_genes.append(g)

        # Build AnnData
        adata = ad.AnnData(
            X   = counts,
            obs = meta,
            var = pd.DataFrame(index=unique_genes)
        )

        if os.path.exists(f_umap):
            umap = pd.read_csv(f_umap, index_col=0)
            adata.obsm["X_umap"] = umap.values

        if os.path.exists(f_pca):
            pca = pd.read_csv(f_pca, index_col=0)
            adata.obsm["X_pca"] = pca.values

        adata.layers["counts"] = adata.X.copy()

        if os.path.exists(f_sct):
            sct = scipy.io.mmread(f_sct).T.tocsr()
            if sct.shape[0] != adata.n_obs or sct.shape[1] != adata.n_vars:
                raise ValueError(
                    f"SCT_data shape {sct.shape} != adata shape ({adata.n_obs}, {adata.n_vars})"
                )
            adata.layers["SCT_data"] = sct.astype(np.float32)
            sct_max = float(adata.layers["SCT_data"].max())
            sct_mean = float(adata.layers["SCT_data"].mean())
            print(
                f"Attached layers['SCT_data']: max={sct_max:.4f}, mean={sct_mean:.4f}"
            )
        else:
            print("No SCT_data mtx from R export (object may lack SCT assay)")

        layer_meta = {"counts": "RNA_counts"}
        if "SCT_data" in adata.layers:
            layer_meta["SCT_data"] = "SCT_data"
        adata.uns["export_assays"] = {"X": "RNA_counts", "layers": layer_meta}

        print(adata)
        print(f"X (counts) max={adata.X.max()}")
        out_path = rds_file[:-4] + ".h5ad"
        adata.write_h5ad(out_path)
        print(f"Saved to {out_path}")

    finally:
        cleanup()   # always runs even if script errors
        print("Cleaned up intermediate files.")

if __name__ == '__main__':
    main()
