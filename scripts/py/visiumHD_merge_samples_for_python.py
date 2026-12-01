# Environment : /mnt/beegfs/home/lmeligay/stagein/kdi_workspace/1928/11.00/envs/conda_xenium

#!/usr/bin/env python3

####################
# Import libraries #
####################

import argparse
import os
import anndata as ad
import scanpy as sc
from scipy.sparse import issparse, csr_matrix

#############
# Arguments #
#############

parser = argparse.ArgumentParser(description='Extracting spatial data from Visium HD samples and merge anndata objects')

# Required arguments
parser.add_argument('-i',
                    '--input',
                    type=str,
                    required=True,
                    action='append',
                    help='Anndata objects .h5ad')

parser.add_argument('-o',
                    '--output',
                    type=str,
                    required=True,
                    help='Output directory')

# Parse arguments
args = parser.parse_args()

adatas = []

# Checking list
print(f"Number of samples : {len(args.input)}")

###########################################
# Extracting spatial data for each sample #
###########################################

for file_path in args.input:
    sample_filename = os.path.basename(file_path)
    print(f"Working on : {sample_filename}...")
        
    adata = sc.read_h5ad(file_path)

    # Using hollow matrix (better for memory)
    if not issparse(adata.X):
        adata.X = csr_matrix(adata.X)
            
    if "counts" in adata.layers and not issparse(adata.layers["counts"]):
        adata.layers["counts"] = csr_matrix(adata.layers["counts"])

    # Creating obsm[spatial] using barcode pattern
    if "spatial" not in adata.obsm:
        
        barcodes = adata.obs["barcode"] 
            
        # Barcode pattern : s_008um_[ROW]_[COL]-1
        coords = barcodes.str.extract(r"s_008um_(\d+)_(\d+)").astype(int) 
        
        # coords[0] = y (rows) ; coords[1] = x (columns)
        
        adata.obsm["spatial"] = coords[[1, 0]].to_numpy() # format [x, y] (column, row) for Scanpy

    adatas.append(adata)

###################
# Merging anndata #
###################

print("Starting merge...")

adata_merged = ad.concat(
    adatas, 
    join="inner",
    merge="same",
    index_unique="_"
    )


adata_merged.strings_to_categoricals() # save RAM

# Saving final object
output_filepath = os.path.join(args.output, "visiumHD_14_samples_merged.h5ad")

print(f"Saving merged object at : {output_filepath}")
adata_merged.write_h5ad(output_filepath, compression="gzip") # gzip to save RAM
print("DONE !")

