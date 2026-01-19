import argparse
import anndata
import scanpy as sc
import numpy as np
import scipy.sparse as sp
import sys

from pathlib import Path
from sklearn.decomposition import PCA

# add directory workflow/scripts for modules searching
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from utils.utils_tuning import subset_by_samples

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--adata_in", 
        required=True
    )
    parser.add_argument(
        "--samples", 
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--post_merge_processing_morphology_out",
        required=True
    )
    parser.add_argument(
        "--morphology_features_in",
        required=True
    )
    parser.add_argument(
        "--batch_key",
        required=True
    )
    return parser.parse_args()

def run_post_merge_processing(
    adata: anndata.AnnData,
    n_components: int = 50
    ) -> None:
    # Step 1: PCA on morphology embeddings
    morphology_features = adata.obsm["morphology_features"]
    pca = PCA(n_components=n_components)
    adata.obsm["X_pca_morphology"] = pca.fit_transform(morphology_features)
    
    return adata.obsm["X_pca_morphology"]
    

if __name__ == "__main__":
    args = parse_args()

    print(f"[DEBUG] samples: {args.samples}")
    adata = sc.read_h5ad(args.adata_in)
    print("[DEBUG] Successfully read in AnnData object")
    
    morphology_features = np.load(args.morphology_features_in)
    print("[DEBUG] Successfully read in morphology features")

    adata.obsm["morphology_features"] = morphology_features
    
    adata = subset_by_samples(adata, args.samples)
    X_pca_morphology = run_post_merge_processing(
        adata,
        n_components=20
    )
    np.save(args.post_merge_processing_morphology_out, X_pca_morphology)
    print("[DEBUG] Successfully saved X_pca_morphology")