import anndata
import argparse
import numpy as np 
import pandas as pd

from typing import List
from scipy.sparse import issparse, csr_matrix

def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--adata_in_list",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--morphology_features_out",
        required=True
    )
    parser.add_argument(
        "--dataset",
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

def run_merge(adata_in_list: List[str]) -> anndata.AnnData:
    combined_list = []
    for adata_in in adata_in_list:
        adata_sample = anndata.read_h5ad(adata_in)

        # Unique obs_names for cells
        adata_sample.obs_names_make_unique()

        # Collapse duplicate genes by summing expression
        adata_sample = collapse_duplicate_vars(
            adata=adata_sample
        )

        # Check for duplicated genes after collapsing
        num_dup = adata_sample.var_names.duplicated().sum()
        if num_dup > 0:
            raise Exception(
                f"Found {num_dup} duplicated gene names after collapsing. "
                "Please double-check the merging and collapsing logic."
            )
        
        sample_id = str(adata_sample.obs["sample"].unique()[0])
        donor_id = str(adata_sample.obs["donor"].unique()[0])

        # Rename keys in .uns["spatial"] to sample_id for consistency 
        spatial_keys = list(adata_sample.uns.get("spatial", {}).keys())
        if "library_id" in spatial_keys:
            adata_sample.uns["spatial"][sample_id] = adata_sample.uns["spatial"].pop("library_id")
        elif sample_id not in spatial_keys and len(spatial_keys) == 1:
            adata_sample.uns["spatial"][sample_id] = adata_sample.uns["spatial"].pop(spatial_keys[0])

        combined_list.append((donor_id, sample_id, adata_sample))

    combined_list.sort(key=lambda x: (x[0], x[1]))
    donor_id_list, sample_id_list, adata_list = zip(*combined_list)
    print(f"[DEBUG]: Successfully preprocessed {len(adata_list)} AnnData objects with unique cells and collapsed duplicate genes.")

    adata_merged = anndata.concat(
        adata_list,
        axis=0,
        label="sample",
        keys=sample_id_list,
        index_unique="-",
        join="inner",
        merge="unique", 
    )

    gene_sets = [set(adata.var_names) for adata in adata_list]
    all_genes = set.union(*gene_sets)
    common_genes = set.intersection(*gene_sets)
    print(f"[DEBUG] Total unique genes across all samples (union): {len(all_genes)}")
    print(f"[DEBUG] Genes common to all samples (intersection): {len(common_genes)}")
    print(f"[DEBUG] Genes in merged AnnData (with join='inner'): {adata_merged.n_vars}")

    spatial_dict = {}
    for adata_sample in adata_list:
        if "spatial" in adata_sample.uns:
            spatial_dict.update(adata_sample.uns["spatial"])
    adata_merged.uns["spatial"] = spatial_dict

    return adata_merged


def main():
    args = parse_args()

    adata_merged = run_merge(adata_in_list=args.adata_in_list)

    # Remove Pigment spots in 10x_TuPro dataset 
    # Remove Unassigned and LN spots in TLS dataset
    print(f"[DEBUG] dataset {args.dataset}")
    if args.dataset == "10x_TuPro":
        adata_merged = adata_merged[adata_merged.obs["ground_truth"]!="Pigment"]
    elif args.dataset == "TLS":
        filtered_out_list = ["UNASSIGNED", "LN"]
        adata_merged = adata_merged = adata_merged[~adata_merged.obs["ground_truth"].isin(filtered_out_list)]
        
    adata_merged.layers["counts"] = adata_merged.X.copy()
    print("[DEBUG] Successfully stored raw count matrix to 'counts' layer")

    morphology_features = adata_merged.obsm["morphology_features"].copy()
    del adata_merged.obsm["morphology_features"]
    print("[DEBUG] Successfully removed morphology embeddings from merged AnnData object")

    np.save(args.morphology_features_out, morphology_features)
    print("[DEBUG] Successfully saved morphology embeddings")

if __name__ == "__main__":
    main()
