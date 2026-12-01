#################
# Load Packages #
#################

import scanpy as sc 
import argparse

##################
# Create options #
##################

parser = argparse.ArgumentParser(description='Creation of adata objects from samples')

# Required arguments
parser.add_argument('--inputDir', type=str, required=True, help='Path to the Xenium ranger output of xenium data')
parser.add_argument('--sampleName', type=str, required=True, help='Name of the sample')
parser.add_argument('--outputDir', type=str, required=True, help='Path to output directory')

# Parse arguments
args = parser.parse_args()

######################
# Import Xenium data #
######################

# Create adata object
adata = sc.read_10x_mtx(args.inputDir)

# Check adata object
adata

# Save seurat object
print("Saving adata object")
adata.write_h5ad(args.outputDir + '/' + args.sampleName + '_xenium_adata_raw.h5ad')