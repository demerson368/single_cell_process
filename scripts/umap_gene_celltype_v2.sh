#!/bin/bash
# Wrapper for umap_gene_celltype_v2.py — focal cell-type + optional obs overlay (neon)
#
# Example A: Glut colored by Ptprc; neon rabies+ only on Glut cells (default)
#   bash scripts/umap_gene_celltype_v2.sh
#
# Example B: all cell types colored by Ptprc; neon on all rabies+ cells
#   bash scripts/umap_gene_celltype_v2.sh --focal-cell-type all
#
# Example C: any overlay obs column
#   bash scripts/umap_gene_celltype_v2.sh --overlay-col batch --overlay-value D87
#
# Example D: neon rabies+ everywhere (not limited to Glut)
#   bash scripts/umap_gene_celltype_v2.sh --overlay-global
#
# Example E: overlay-only (no Ptprc coloring)
#   bash scripts/umap_gene_celltype_v2.sh --gene none

#set -euo pipefail

#SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
#source "$(conda info --base)/etc/profile.d/conda.sh"
#conda activate scrna45
#export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib"
#mkdir -p "${MPLCONFIGDIR}"

#tumor merged (with rabies_assignment in obs):
H5AD_DIR="/research/groups/mackgrp/home/common/Analysis/seqData.Tuyu/RABV_scRNAseq_202507/Dan_Emerson_analysis/merged_tumor_v1_broad/"
H5AD_FILE="${H5AD_DIR}/integrated_tumor_v1_broad_ambient_corrected_v2_mito_doublet_removal_SCT_update_rabies_assignment.h5ad"

#nontumor merged:
#H5AD_DIR="/research/groups/mackgrp/home/common/Analysis/seqData.Tuyu/RABV_scRNAseq_202507/Dan_Emerson_analysis/merged_dJ33_J51_D87_J58_J59_J61_D85_J52_broad/"
#H5AD_FILE="${H5AD_DIR}/integrated_dJ33_J51_D87_J58_J59_J61_D85_J52_broad_ambient_corrected_v2_mito_doublet_removal_SCT_update_rabies_assignment.h5ad"

python scripts/umap_gene_celltype_v2.py \
  --h5ad "${H5AD_FILE}" \
  --gene Ptprc \
  --log \
  --cell-type-col cell_type \
  --focal-cell-type Glut \
  --overlay-col rabies_assignment \
  --overlay-value positive \
  --summary-csv \
  --summary-cross-csv \
  --interactive-html \
  "$@"
