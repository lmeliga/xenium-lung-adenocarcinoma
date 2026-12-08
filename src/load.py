#################
# Load Packages #
#################

import scanpy as sc 

#########
# Paths #
#########

pathToRawData = "data/raw/"
pathToProcessedData = "data/processed/"

######################
# Import Xenium data #
######################

# to create anndata object, function read_10x_(mtx or h5) needed
# The function looks for matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz. 

# Create anndata object
print("Creating anndata object")
adata = sc.read_10x_h5(pathToRawData + "cell_feature_matrix.h5")

# Alternative 
print("Creating anndata object")
# adata = sc.read_10x_mtx(pathToData + "cell_feature_matrix/") # The files need to be extracted from cell_feature_matrix.tar.gz beforehand 

# Check anndata object
print("Checking anndata object")
print(adata)

# Save anndata object
print("Saving anndata object")
adata.write_h5ad(pathToProcessedData + 'xenium_adata.h5ad')

