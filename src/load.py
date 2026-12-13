#################
# Load Packages #
#################

from spatialdata_io import xenium

#########
# Paths #
#########

pathToXeniumDir = "data/raw/"
pathToOutput = "data/processed/"

###########################
# AnnData object creation #
###########################

# Load xenium data
print("Loading Xenium data with spatialdata_io...")
sdata = xenium(pathToXeniumDir)  # sdata is an object that has all data organized. Data container (images, spatial coordinates, gene expression, tables...)
print("Done !\n")

# Extracting data
print("Extracting AnnData table...")
adata = sdata["table"].copy()
print("Done !\n")

# Checking AnnData object
print("Checking AnnData object:")
print(adata)
print("\n")

# Saving AnnData object
print("Saving AnnData object...")
adata.write_h5ad(pathToOutput + 'xenium_adata.h5ad')
print("Done !\n")

print("Your data are ready for analysis.")
