import argparse
import sys
import os
import shutil
import numpy as np
import scanpy as sc
import pandas as pd
import time

from pathlib import Path
from scib_metrics.benchmark import (
        Benchmarker, 
        BioConservation, 
        BatchCorrection
)
from scib_metrics import bras, ilisi_knn, clisi_knn
from scib_metrics.nearest_neighbors import NeighborsResults, pynndescent

# Add workflow/scripts directory for module imports
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from utils.utils_tuning import subset_by_samples
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics import normalized_mutual_info_score, silhouette_score

def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--adata_in",
        required=True
    )
    parser.add_argument(
        "--clusters_in_list",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--latent_in_list",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--sample_in_list",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--score_out",
        required=True
    )
    parser.add_argument(
        "--batch_key",
        required=True
    )
    parser.add_argument(
        "--eval_samples", 
        nargs='+',
        required=True
    )
    return parser.parse_args()

def main():
    start_time = time.time()
    print("[DEBUG] Parsing arguments...")
    args = parse_args()

    # Read AnnData
    print(f"[DEBUG] Reading AnnData from: {args.adata_in}")
    adata = sc.read(args.adata_in)

    adata_subset = subset_by_samples(adata, args.eval_samples)
    del adata

    scores = []
    for cluster_path, latent_path, samples in list(zip(args.clusters_in_list, args.latent_in_list, args.sample_in_list)):
        print(f"[DEBUG]: samples = {samples}")
        adata_samples = adata_subset[adata_subset.obs["sample"].isin(samples.split("_")), :]
        cluster = np.load(cluster_path, allow_pickle=True)
        latent = np.load(latent_path)
        print(f"[DEBUG]: cluster shape = {cluster.shape}")
        print(f"[DEBUG]: latent shape = {latent.shape}")
        adata_samples.obsm["latent"] = latent


        ari_score = adjusted_rand_score(adata_samples.obs["ground_truth"], cluster)
        nmi_score = normalized_mutual_info_score(adata_samples.obs["ground_truth"], cluster)

        sil_ground_truth = silhouette_score(latent, adata_samples.obs["ground_truth"])
        sil_batch_key =  silhouette_score(latent, adata_samples.obs[args.batch_key])

        neighbor_results = pynndescent(
            X=latent,          
            n_neighbors=90,
            random_state=0,
            n_jobs=1
        )

        ilisi_score = ilisi_knn(
            X=neighbor_results,
            batches=adata_samples.obs[args.batch_key],
            scale=False
        )

        clisi_score = clisi_knn(
            X=neighbor_results, 
            labels=adata_samples.obs["ground_truth"],
            scale=False
        )
        scores.append([samples, ari_score, nmi_score, sil_ground_truth, sil_batch_key, ilisi_score, clisi_score])
    
    scores_df = pd.DataFrame(scores, columns=["samples", "ARI", "NMI", "Silhouette label", "Silhouette batch", "iLISI", "cLISI"])
    scores_df.loc[len(scores_df)] = [
        "all", 
        scores_df["ARI"].mean(), 
        scores_df["NMI"].mean(), 
        scores_df["Silhouette label"].mean(),
        scores_df["Silhouette batch"].mean(),
        scores_df["iLISI"].mean(),
        scores_df["cLISI"].mean(),
    ]
    print("== Metrics ==")
    with pd.option_context('display.max_rows', None, 'display.max_columns', None):
        print(scores_df)
    scores_df.to_csv(args.score_out, index=True)
    print(f"[INFO] Saved best metrics to {args.score_out}")

if __name__ == "__main__":
    main()

