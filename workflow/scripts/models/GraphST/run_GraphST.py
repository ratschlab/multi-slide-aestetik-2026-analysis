import argparse
import torch
import json
import os
import yaml
import anndata
import numpy as np
import scanpy as sc
import pandas as pd

from scipy.sparse import issparse, csr_matrix
from GraphST import GraphST
from GraphST.utils import clustering
from typing import List, Tuple

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
os.environ["R_HOME"] = "/cluster/apps/grlab/jusdai/conda/envs/GraphST/lib/R"
os.environ["R_USER"] = "/cluster/apps/grlab/jusdai/conda/envs/GraphST/lib/R/library"

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--param_file",
        required=True
    )
    parser.add_argument(
        "--samples",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--aligned_spatial_in_list",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--adata_in_list",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--clusters_out",
        required=True
    )
    parser.add_argument(
        "--latent_out",
        required=True
    )
    parser.add_argument(
        "--batch_key",
        required=True
    )
    return parser.parse_args()

def collapse_duplicate_vars(
    adata: anndata.AnnData) -> anndata.AnnData:
    """
    Collapse duplicated variables in AnnData by summing their expression values.
    """
    if adata.var_names.is_unique:
        return adata

    print("[DEBUG] Found duplicated gene names. Collapsing by summing expression...")
    print(f"[DEBUG] Shape of AnnData object: {adata.shape}")
    genes_to_indices = pd.Series(range(len(adata.var_names)), index=adata.var_names).groupby(level=0).indices

    print("[DEBUG] Genes with multiple indices:")
    for gene, indices in genes_to_indices.items():
        if len(indices) > 1:
            print(f"{gene}: {list(indices)}")

    keep_mask = np.ones(adata.n_vars, dtype=bool)

    if issparse(adata.X):
        dense_X = adata.X.toarray()
    else:
        dense_X = adata.X.copy()
    
    for gene, indices in genes_to_indices.items():
        if len(indices) > 1:
            aggregated_col = dense_X[:, indices].sum(axis=1)
            dense_X[:, indices[0]] = aggregated_col

            for idx in indices[1:]:
                keep_mask[idx] = False
    
    if issparse(adata.X):
        adata.X = csr_matrix(dense_X)
    else:
        adata.X = dense_X

    adata = adata[:, keep_mask].copy()   
    print(f"[DEBUG] Shape of AnnData object after collapsing duplicate genes: {adata.shape}")
    return adata

def add_aligned_spatial_merge(combined_list: List[Tuple[str, str, str]]) -> anndata.AnnData:
    adatas = []
    sample_ids = []
    for _, aligned_spatial_path, adata_path in combined_list:
        adata = anndata.read_h5ad(adata_path)
        adata = collapse_duplicate_vars(adata)

        # Replace spatial with aligned spatial coordinates
        aligned_spatial = np.load(aligned_spatial_path)
        adata.obsm["spatial"] = aligned_spatial

        adata.obs_names_make_unique()

        # Get the sample/library ID from the sample column
        sample_id = str(adata.obs["sample"].unique()[0])
        sample_ids.append(sample_id)

        # Ensure .uns["spatial"] uses the sample_id as key
        spatial_keys = list(adata.uns.get("spatial", {}).keys())
        if "library_id" in spatial_keys:
            adata.uns["spatial"][sample_id] = adata.uns["spatial"].pop("library_id")
        elif sample_id not in spatial_keys and len(spatial_keys) == 1:
            # If there's a single spatial key but it's not the sample_id, rename it
            adata.uns["spatial"][sample_id] = adata.uns["spatial"].pop(spatial_keys[0])
        adatas.append(adata)

    adata_merged = anndata.concat(
        adatas,
        axis=0,
        label="sample",
        keys=sample_ids,
        index_unique="-"
    )

    spatial_dict = {}
    for ad in adatas:
        if "spatial" in ad.uns:
            spatial_dict.update(ad.uns["spatial"])
    adata_merged.uns["spatial"] = spatial_dict

    return adata_merged

def main():
    args = parse_args()

    print(f"[DEBUG] Samples: {args.samples}")
    print("[DEBUG] Create output directory for clusters if it doesn't exist")
    
    with open(args.param_file, 'r') as stream:
        params_dict = yaml.safe_load(stream)
    print(f"[DEBUG] parameter combination: {json.dumps(params_dict, indent=4)}")
    radius = int(params_dict["radius"])
    del params_dict["radius"]

    print("[DEBUG] Combined samples, aligned spatial path and adata path:")
    combined_list = list(zip(args.samples, args.aligned_spatial_in_list, args.adata_in_list))
    for sample, aligned_spatial_path, adata_path in combined_list:
        print(f"{sample} | {aligned_spatial_path} | {adata_path}")

    adata_merged = add_aligned_spatial_merge(combined_list=combined_list)
    
    # Save sample labels in adata.obs["data"]
    adata_merged.obs["data"] = adata_merged.obs["sample"].copy()

    # Remove .obsm["image_features"] to save memory
    del adata_merged.obsm["morphology_features"]
    
    # Data preprocessing is done internally
    # Run GraphST
    model = GraphST.GraphST(adata_merged, device=device, **params_dict)
    adata_merged = model.train()
    print("[DEBUG] Successfully finished running GraphST")

    # Compute clustering 
    num_clusters = adata_merged.obs.ground_truth.unique().size
    clustering(
        adata_merged,
        num_clusters , 
        radius=radius, 
        method="mclust", 
        refinement=radius > 0
    )
    cluster = adata_merged.obs.domain.values
    print("[DEBUG] Successfully finished clustering with mclust")
    print(f"[DEBUG] clusters length: {len(cluster)}")

    # Save clusterings and latent embeddings
    clusters_out_dir = os.path.dirname(args.clusters_out)
    if not os.path.exists(clusters_out_dir):
        os.makedirs(clusters_out_dir)
    
    latent_out_dir = os.path.exists(args.latent_out)
    if not os.path.exists(latent_out_dir):
        os.makedirs(latent_out_dir)

    np.save(args.latent_out, adata_merged.obsm["emb_pca"])
    np.save(args.clusters_out, cluster)     
    print("[DEBUG] Successfully saved clusters")

if __name__ == "__main__":
    main()