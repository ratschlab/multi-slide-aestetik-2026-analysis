import argparse
import scanpy as sc
import sys
import numpy as np
import os
from sklearn.decomposition import PCA
from pathlib import Path


# add directory workflow/scripts for modules searching
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
from model.embedding import embed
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
        "--model_dir", 
        required=True
    )
    parser.add_argument(
        "--latent_out",
        required=True
    )
    parser.add_argument(
        "--embedding_out",
        required=True
    )
    parser.add_argument(
        "--batch_key",
        required=True
    )
    return parser.parse_args()


def main():
    args = parse_args()
    print(f"[DEBUG] Samples: {args.samples}")

    adata = sc.read_h5ad(args.adata_in)
    print("[DEBUG] Successfully loaded AnnData object")

    adata.X = adata.layers["counts"]
    print("[DEBUG] Successfully replaced .X with raw count matrix")

    adata_subset = subset_by_samples(adata, sample_list=args.samples)
    del adata
    import gc
    gc.collect()
    print("[DEBUG] Successfully subsetted by batches")
    print(f"[DEBUG] Shape of AnnData object before filtering: {adata_subset.shape}")

    sc.pp.filter_genes(adata_subset, min_cells=10)
    sc.pp.normalize_total(adata_subset, target_sum=1e4)
    sc.pp.log1p(adata_subset)
    print("[DEBUG] Successfully preprocessed AnnData object")

    batch_key = args.batch_key
    embed_adata = embed(
        adata_or_file=adata_subset,
        model_dir=args.model_dir,
        batch_key=batch_key,
        batch_size=64,
    )

    print("[DEBUG] Successfully computed embeddings")
    embeddings = embed_adata.obsm["CancerGPT"]

    os.makedirs(os.path.dirname(args.embedding_out), exist_ok=True)
    os.makedirs(os.path.dirname(args.latent_out), exist_ok=True)
    np.save(args.embedding_out, embeddings)
    print(f"[DEBUG] Successfully saved full embeddings of shape {embeddings.shape}")
    
    pca = PCA(n_components=20)
    latent = pca.fit_transform(embeddings)
    np.save(args.latent_out, latent)
    print(f"[DEBUG] Successfully saved reduced PCA latent representations of shape {latent.shape}")


if __name__ == "__main__":
    main()