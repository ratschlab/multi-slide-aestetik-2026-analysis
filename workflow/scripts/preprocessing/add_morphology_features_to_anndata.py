import argparse
import anndata
import numpy as np

#=====================================================================#
#                       Input Argument Parsing                        #
#=====================================================================#
parser = argparse.ArgumentParser() 

parser.add_argument(
    "--adata_in",
    required=True
)
parser.add_argument(
    "--morphology_features_path",
    required=True
)
parser.add_argument(
    "--adata_out",
    required=True
)

args = parser.parse_args()

adata_in = args.adata_in
morphology_features_path = args.morphology_features_path 
adata_out = args.adata_out

#=====================================================================#
#                             Data Loading                            #
#=====================================================================#
adata = anndata.read_h5ad(adata_in)
morphology_features = np.load(morphology_features_path)

#=====================================================================#
#                  Add Morphology Features Embedding                  #
#=====================================================================#
adata.obsm["morphology_features"] = morphology_features

#=====================================================================#
#                          Save Embeddings                            #
#=====================================================================#
adata.write(adata_out)