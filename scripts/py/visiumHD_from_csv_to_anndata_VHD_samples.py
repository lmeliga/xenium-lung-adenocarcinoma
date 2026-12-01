# Environment : /mnt/beegfs/home/lmeligay/stagein/kdi_workspace/1928/11.00/envs/conda_xenium

####################
# Import libraries #
####################

import anndata as ad 
import pandas as pd
from scipy import sparse
import os
import argparse
import sys

#############
# Arguments #
#############

parser = argparse.ArgumentParser(description='Creating anndata objects from csv files')

# Required arguments
parser.add_argument('--inputDir',
                    type=str,
                    required=True,
                    help='Input directory')

parser.add_argument('--sampleName',
                    type=str,
                    required=True,
                    help='Visium HD sample name')

parser.add_argument('--outputDir',
                    type=str,
                    required=True,
                    help='Output directory')

# Parse arguments
args = parser.parse_args()

print(f"########## Working on {args.sampleName} ###########")

# Importing metadata
print("Loading metadata...")
md = pd.read_csv(os.path.join(args.inputDir, f"{args.sampleName}_metadata.csv"), index_col=0)

# Importing counts
print("Optimized reading of raw counts file (chunk by chunk)...")
chunks = []
gene_names = []
spot_names = None

for chunk in pd.read_csv(os.path.join(args.inputDir, f"{args.sampleName}_counts.csv"), index_col=0, chunksize =1000):
    if spot_names is None: 
        spot_names = chunk.columns.tolist() # fetch names of the bins 
    gene_names.extend(chunk.index.tolist()) # fetch genes names

    # Conversion to hollow matrix 
    chunks.append(sparse.csr_matrix(chunk.values))

print("Creating the hollow matrix...")
counts_sparse = sparse.vstack(chunks)

print("Creating Anndata object...") 
# Transposition : bins become lines (obs) and genes, columns (vars)
adata = ad.AnnData(
    X=counts_sparse.T.tocsr(),
    obs=md
)
adata.var_names = gene_names

# Control step : making sure that obs index corresponds each other
if len(spot_names) == adata.n_obs:
    adata.obs_names = spot_names

print("Adding raw counts layer...")
adata.layers["counts"] = adata.X.copy()

adata.write_h5ad(os.path.join(args.outputDir, f"{args.sampleName}_visiumHD_anndata.h5ad"), compression="gzip")

print(f"\n ########## DONE ! Anndata ready for {args.sampleName} ###########")
