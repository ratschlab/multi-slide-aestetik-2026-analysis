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
from scib_metrics import bras
from sklearn.cluster import KMeans
from sklearn.metrics import normalized_mutual_info_score, silhouette_score, adjusted_rand_score
# Add workflow/scripts directory for module imports
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from utils.utils_tuning import subset_by_samples

def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--adata_in",
        required=True
    )
    parser.add_argument(
        "--cluster_in",
        required=True
    )
    parser.add_argument(
        "--latent_in",
        required=True
    )
    parser.add_argument(
        "--eval_samples",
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
        "--dataset",
        required=True
    )
    return parser.parse_args()


def main():
    print("[DEBUG] Parsing arguments...")
    args = parse_args()

    # Read AnnData object
    print(f"[DEBUG] Reading AnnData from: {args.adata_in}")
    adata = sc.read(args.adata_in)

    # Subset to samples
    print(f"[DEBUG] Subsetting AnnData to samples {args.eval_samples}")
    adata_subset = subset_by_samples(adata, sample_list=args.eval_samples)
    sc.pp.filter_genes(adata_subset, min_counts=1)
    del adata

    # Filter out all unassigned spots
    mask = adata_subset.obs["ground_truth"] != "UNASSIGNED"
    adata_subset = adata_subset[mask].copy()

    ground_truth = adata_subset.obs["ground_truth"]

    cluster = np.load(args.cluster_in, allow_pickle=True)
    latent = np.load(args.latent_in)

    cluster = cluster[mask]
    latent = latent[mask]

    adata_subset.obsm["latent"] = latent

    ari_score = adjusted_rand_score(adata_subset.obs["ground_truth"], cluster)
    nmi_score = normalized_mutual_info_score(adata_subset.obs["ground_truth"], cluster)
    # bras_score = bras(
    # X = latent,
    # labels = adata_subset.obs["ground_truth"],
    #     batch = adata_subset.obs[args.batch_key]
    # )
    scib_bm = Benchmarker(
        adata_subset,
        batch_key=args.batch_key,
        label_key="ground_truth",
        bio_conservation_metrics=BioConservation(
            clisi_knn=True,
            isolated_labels=True,
            nmi_ari_cluster_labels_kmeans=False,
            silhouette_label=True
        ),
        batch_correction_metrics=BatchCorrection(
            bras=False,
            pcr_comparison=False,
            kbet_per_label=True,
            ilisi_knn=True
        ),
        embedding_obsm_keys=["latent"],
        n_jobs=1
    )
    scib_bm.benchmark()
    scib_bm_df = scib_bm.get_results()

    num_donors = len(adata_subset.obs["donor"].unique())
    num_samples = len(adata_subset.obs["sample"].unique())
    kmeans_donor = KMeans(n_clusters=num_donors, random_state=0)
    kmeans_sample = KMeans(n_clusters=num_samples, random_state=0)
    adata_subset.obs["kmeans_donor"] = kmeans_donor.fit_predict(latent).astype(str)
    adata_subset.obs["kmeans_sample"] = kmeans_sample.fit_predict(latent).astype(str)
    ari_kmeans_donor_score = adjusted_rand_score(adata_subset.obs["kmeans_donor"], adata_subset.obs["donor"])
    ari_kmeans_sample_score = adjusted_rand_score(adata_subset.obs["kmeans_sample"], adata_subset.obs["sample"])

    sil_ground_truth_full = silhouette_score(latent, adata_subset.obs["ground_truth"])
    sil_donor_full = silhouette_score(latent, adata_subset.obs["donor"])
    sil_batch_key_full =  silhouette_score(latent, adata_subset.obs[args.batch_key])
    sil_ground_truth_reduced = silhouette_score(latent[:,:2], adata_subset.obs["ground_truth"])
    sil_batch_key_reduced =  silhouette_score(latent[:,:2], adata_subset.obs[args.batch_key])

    bio_metrics = {
        "nmi": nmi_score,
        "ari": ari_score,
        "silhouette_label_full": sil_ground_truth_full,
        "silhouette_label_reduced": sil_ground_truth_reduced,
        "isolated_labels": scib_bm_df.loc["latent", "Isolated labels"],
        "clisi": scib_bm_df.loc["latent", "cLISI"],
    }

    batch_metrics = {
        # "bras": bras_score,
        "ilisi": scib_bm_df.loc["latent", "iLISI"],
        "kbet": scib_bm_df.loc["latent", "KBET"],
        "graph_connectivity": scib_bm_df.loc["latent", "Graph connectivity"],
        "ari_kmeans_donor": ari_kmeans_donor_score,
        "ari_kmeans_sample": ari_kmeans_sample_score,
        "sil_batch_key_full": sil_batch_key_full,
        "sil_batch_key_reduced": sil_batch_key_reduced,
        "sil_donor_full": sil_donor_full

    }

    metrics_dict = bio_metrics | batch_metrics

    print(metrics_dict)

    metrics_df = pd.DataFrame([metrics_dict])
    metrics_df.to_csv(args.score_out, index=True)
    print(f"[INFO] Successfully saved metrics to {args.score_out}")


if __name__ == "__main__":
    main()


