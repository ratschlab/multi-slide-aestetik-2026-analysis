import torch 
import argparse
import json
import numpy as np
import scanpy as sc
from torchvision.models import inception_v3, Inception_V3_Weights
from torchvision import transforms

from aestetik.utils.utils_morphology import extract_morphology_embeddings

#=====================================================================#
#                       Input Argument Parsing                        #
#=====================================================================#
parser = argparse.ArgumentParser()

parser.add_argument(
    "--adata_in",
    required=True
)
parser.add_argument(
    "--json_path",
    required=True
)
parser.add_argument(
    "--img_path",
    required=True
)
parser.add_argument(
    "--features_out",
    required=True
)

args = parser.parse_args()

adata_in = args.adata_in
json_path = args.json_path 
img_path = args.img_path 
features_out = args.features_out

#=====================================================================#
#              Data Loading and Parameter Initialization              #
#=====================================================================#
spot_diameter_fullres = round(json.load(open(json_path))["spot_diameter_fullres"])
adata = sc.read(adata_in)
n_components = 100

#=====================================================================#
#              Inception_v3_Weights Feature Extraction                #
#=====================================================================#

weights = Inception_V3_Weights.DEFAULT
morphology_model = inception_v3(weights=weights)
morphology_model.fc = torch.nn.Identity()

morphology_model.eval()
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
feature_dim = 2048 

preprocess = transforms.Compose([
                transforms.ToTensor(),
                weights.transforms(antialias=True)
])

features_inception_v3 = extract_morphology_embeddings(img_path, 
                                             morphology_model,
                                             x_pixel=adata.obs.y_pixel, 
                                             y_pixel=adata.obs.x_pixel, 
                                             spot_diameter=spot_diameter_fullres,
                                             device=device,
                                             n_components=n_components,
                                             feature_dim=feature_dim,
                                             preprocess=preprocess,
                                             apply_pca=False)

#=====================================================================#
#                          Save Embeddings                            #
#=====================================================================#
np.save(features_out, features_inception_v3)