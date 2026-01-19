import argparse
import sys
import scanpy as sc
import numpy as np

from pathlib import Path
from sklearn.decomposition import PCA
from aestetik.utils.utils_clustering import clustering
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
        "--latent_in",
        required=True
    )
    parser.add_argument(
        "--cluster_out", 
        required=True
    )
    parser.add_argument(
        "--samples",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--dataset",
        required=True
    )
    return parser.parse_args()

def main():
    args = parse_args()

    adata = sc.read_h5ad(args.adata_in)
    print(f"[DEBUG] Loaded AnnData with {adata.n_obs} cells and {adata.n_vars} genes.")

    batch_integrated_embeddings = np.load(args.latent_in)
    print(f"[DEBUG] Loaded latent representation of shape {batch_integrated_embeddings.shape}.")
    pca = PCA(n_components=20, random_state=0)
    batch_integrated_embeddings = pca.fit_transform(batch_integrated_embeddings)

    print(f"[DEBUG] Using samples: {args.samples}")
    adata_subset = subset_by_samples(adata, sample_list=args.samples)
    del adata
    print(f"[DEBUG] Subsetted to {adata_subset.n_obs} training cells.")

    adata_subset.obsm["latent"] = batch_integrated_embeddings
    print("[DEBUG] Successfully stored latent representation in adata_train.obsm['latent'].")

    labels = adata_subset.obs["ground_truth"].unique()
    has_unassigned = "UNASSIGNED" in labels

    num_cluster = len(labels) - (1 if has_unassigned else 0)

    print(f"[DEBUG] Number of clusters from ground truth: {num_cluster}")
    print(f"[DEBUG] Contains 'UNASSIGNED' label: {has_unassigned}")

    if args.dataset == "maynard_human_brain_analysis":
        method = "bgm"
    else:
        method = "kmeans"

    clustering(
        adata_subset,
        num_cluster=num_cluster,
        used_obsm="latent",
        method=method,
        used_obs_sample="sample"
    )
    cluster = adata_subset.obs["latent_cluster"].values

    np.save(args.cluster_out, cluster)
    
    print(f"[DEBUG] Successfully saved the clustering to {args.cluster_out}")


if __name__ == "__main__":
    main()
