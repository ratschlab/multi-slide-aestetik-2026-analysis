import torch 
import argparse
import json
import numpy as np
import scanpy as sc
from torchvision.models import inception_v3, Inception_V3_Weights
from torchvision import transforms
import sys

from pathlib import Path
from aestetik.utils.utils_morphology import extract_morphology_embeddings

# add directory workflow/scripts for modules searching
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from preprocessing.morphology_model import get_morphology_model_and_preprocess

def parse_args():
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
    parser.add_argument(
        "--image_feature_model", 
        required=True
    )

    return parser.parse_args()

def main():
    args = parse_args()
    adata_in = args.adata_in
    json_path = args.json_path 
    img_path = args.img_path 
    features_out = args.features_out
    image_feature_model = args.image_feature_model
    print(f"[DEBUG] Image feature model: {image_feature_model}")

    spot_diameter_fullres = round(json.load(open(json_path))["spot_diameter_fullres"])
    adata = sc.read(adata_in)

    device = torch.device("cuda")
    morphology_model, preprocess, feature_dim = get_morphology_model_and_preprocess(
        model_name=image_feature_model, device=device)
    morphology_model = morphology_model.to(device)

    morphology_features = extract_morphology_embeddings(img_path, 
                                             morphology_model,
                                             x_pixel=adata.obs.y_pixel, 
                                             y_pixel=adata.obs.x_pixel, 
                                             spot_diameter=spot_diameter_fullres,
                                             device=device,
                                             feature_dim=feature_dim,
                                             preprocess=preprocess,
                                             apply_pca=False)

    np.save(features_out, morphology_features)

if __name__ == "__main__":
    main()