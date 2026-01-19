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
# Add workflow/scripts directory for module imports
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from utils.utils_tuning import subset_by_samples
from sklearn.metrics import adjusted_rand_score
from sklearn.metrics import normalized_mutual_info_score

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--adata_in", 
        required=True
    )
    parser.add_argument(
        "--cluster_paths", 
        nargs='+', 
        required=True
    )
    parser.add_argument(
        "--latent_paths", 
        nargs='+', 
        required=True
    )
    parser.add_argument(
        "--param_dir",
        required=True
    )
    parser.add_argument(
        "--best_params_out",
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
        "--tune_samples", 
        nargs='+',
        required=True
    )
    return parser.parse_args()

def main():
    start_time = time.time()
    print("[DEBUG] Parsing arguments...")
    args = parse_args()

    adata = sc.read_h5ad(args.adata_in)

    # Subset to samples
    print(f"[DEBUG] Subsetting AnnData to samples {args.tune_samples}")
    adata_tune = subset_by_samples(adata, sample_list=args.tune_samples)
    sc.pp.filter_genes(adata_tune, min_counts=1)
    del adata

    scores = []
    best_composite = -10000
    for cluster_path, latent_path in list(zip(args.cluster_paths, args.latent_paths)):
        param_name = os.path.splitext(os.path.basename(cluster_path))[0]
        samples = os.path.basename(os.path.dirname(cluster_path))
        print(f"[DEBUG] parameter file name: {param_name}")
        print(f"[DEBUG]: samples = {samples}")
        adata_samples = adata_tune[adata_tune.obs["sample"].isin(samples.split("_")), :]
        cluster = np.load(cluster_path, allow_pickle=True)
        latent = np.load(latent_path)
        adata_samples.obsm["latent"] = latent 

        ari_score = adjusted_rand_score(adata_samples.obs["ground_truth"], cluster)
        nmi_score = normalized_mutual_info_score(adata_samples.obs["ground_truth"], cluster)
        bras_score = bras(
            X = latent,
            labels = adata_samples.obs["ground_truth"],
            batch = adata_samples.obs[args.batch_key]
        )
        scib_bm = Benchmarker(
            adata_samples,
            batch_key=args.batch_key,
            label_key="ground_truth",
            bio_conservation_metrics=BioConservation(
                clisi_knn=True,
                isolated_labels=True,
                nmi_ari_cluster_labels_kmeans=False,
                silhouette_label=True
            ),
            batch_correction_metrics=BatchCorrection(
                bras=True,
                pcr_comparison=False,
                kbet_per_label=True,
                ilisi_knn=True
            ),
            embedding_obsm_keys=["latent"],
            n_jobs=1
        )
        scib_bm.benchmark()
        scib_bm_df = scib_bm.get_results()
        bio_metrics = {
            "nmi": nmi_score,
            "global_ari": ari_score,
            "silhouette_label": scib_bm_df.loc["latent", "Silhouette label"],
            "isolated_labels": scib_bm_df.loc["latent", "Isolated labels"],
            "clisi": scib_bm_df.loc["latent", "cLISI"],
        }

        batch_metrics = {
            "bras": bras_score,
            "ilisi": scib_bm_df.loc["latent", "iLISI"],
            "kbet": scib_bm_df.loc["latent", "KBET"],
            "graph_connectivity": scib_bm_df.loc["latent", "Graph connectivity"],
        }
        bio_mean = np.mean(list(bio_metrics.values()))
        batch_mean = np.mean(list(batch_metrics.values()))
        composite_score = 0.6 * bio_mean + 0.4 * batch_mean
        scores.append([param_name, ari_score, composite_score])
        
        if composite_score > best_composite:
            best_composite = composite_score
            best_metrics = {**bio_metrics, **batch_metrics}

    scores_df = pd.DataFrame(scores, columns=["params", "ARI", "composite"])
    scores_df = scores_df.groupby("params", as_index=False).agg({
        "ARI": "mean",
        "composite": "mean"
    })

    scores_df = scores_df.sort_values("composite", ascending=False).reset_index(drop=True)
    with pd.option_context('display.max_rows', None, 'display.max_columns', None):
        print(scores_df)
    
    best_row = scores_df.iloc[0]
    best_params = best_row.params
    print(f"[INFO] Best parameter combination: {best_params}")

    print("== Best Metrics ==")
    print(f"ARI = {best_row.ARI}")
    print(f"composite = {best_row.composite}")

    # Save metrics
    best_metrics_df = pd.DataFrame.from_dict(best_metrics, orient='index', columns=['score'])
    best_metrics_df = best_metrics_df.sort_index()
    best_metrics_df.to_csv(args.score_out, index=True)
    print(f"[INFO] Saved best metrics to {args.score_out}")

    # Save best params
    best_param_path = Path(args.param_dir) / f"{best_params}.yaml"
    os.makedirs(Path(args.best_params_out).parent, exist_ok=True)
    print(f"[DEBUG] Source parameter path: {best_param_path}")
    print(f"[DEBUG] Target parameter path: {args.best_params_out}")
    shutil.copy(best_param_path, args.best_params_out)
    print(f"[INFO] Saved best params file to {args.best_params_out}")

    end_time = time.time()
    elapsed = end_time - start_time
    print(f"[INFO] Total computation time: {elapsed:.2f} seconds")
    


if __name__ == "__main__":
    main()
