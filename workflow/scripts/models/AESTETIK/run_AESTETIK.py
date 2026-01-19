import argparse
import sys
import scanpy as sc
import numpy as np
import torch
import yaml
import anndata
import matplotlib.pyplot as plt
import os

from aestetik.AESTETIK import AESTETIK
from aestetik.utils.utils_visualization import visualize
from typing import Optional
from sklearn.decomposition import PCA
from pathlib import Path

# add directory workflow/scripts for modules searching
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))
from utils.utils_tuning import subset_by_samples

def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "--adata_in",
        required=True
    )
    parser.add_argument(
        "--batch_corrected_transcriptomics_in",
        required=True
    )
    parser.add_argument(
        "--batch_corrected_morphology_in",
        required=True
    )
    parser.add_argument(
        "--latent_out",
        required=True
    )
    parser.add_argument(
        "--cluster_out",
        required=True
    )
    parser.add_argument(
        "--param_file_name_AESTETIK",
        required=True
    )
    parser.add_argument(
        "--samples",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--loss_plot_filename",
        default=None
    )
    parser.add_argument(
        "--dataset",
        required=True
    )
    return parser.parse_args()

def run_model(
    adata: anndata.AnnData,
    param_path: str,
    used_obsm_transcriptomics: str,
    used_obsm_morphology: str,
    used_obs_sample: str,
    clustering_method: str,
    loss_plot_path: Optional[str] = None,
    max_epochs: int = 100,
    ) -> None:
    with open(param_path, "r") as stream:
        params = yaml.safe_load(stream)

    morphology_weight = params["mw"]
    window_size = params["ws"]
    refine_cluster = params["rc"]
    max_epochs = params["me"]

    print(f"[DEBUG]: morphology_weight = {morphology_weight}")
    print(f"[DEBUG]: window_size = {window_size}")
    print(f"[DEBUG]: refine_cluster = {refine_cluster}")
    print(f"[DEBUG]: max_epochs = {max_epochs}")
    
    model = AESTETIK(
        nCluster=adata.obs.ground_truth.unique().size,
        latent_dim=20,
        morphology_weight=morphology_weight,
        refine_cluster=refine_cluster,
        max_epochs=max_epochs,
        window_size=window_size,
        n_neighbors=8,
        batch_size=7000,
        clustering_method=clustering_method
    )
    # early_stopping_params = {
    #      "patience": 8,
    #      "min_delta": 0.0
    # }
    model.fit_predict(
        adata,
        used_obsm_transcriptomics=used_obsm_transcriptomics,
        used_obsm_morphology=used_obsm_morphology,
        used_obs_sample=used_obs_sample,
    #    validation_split=0.1,
    #    early_stopping_params=early_stopping_params,
        cluster=True
    )
    
    if loss_plot_path:
        visualize(model=model, plot_loss=True)
        plot_dir = os.path.dirname(loss_plot_path)
        if plot_dir and not os.path.exists(plot_dir):
            os.makedirs(plot_dir)
        plt.savefig(loss_plot_path)
        plt.close()

def main():
    print("Starting main function...")
    args = parse_args()
    print("Arguments obtained:")
    print(args)

    print(f"Sample list: {args.samples}")

    print(f"Reading adata from {args.adata_in} ...")
    adata = sc.read_h5ad(args.adata_in)
    print("AnnData loaded.")

    batch_corrected_transcriptomics = np.load(args.batch_corrected_transcriptomics_in)
    print(f"latent_transcriptomics shape: {batch_corrected_transcriptomics.shape}")
    batch_corrected_morphology = np.load(args.batch_corrected_morphology_in)
    print(f"latent_morphology shape: {batch_corrected_morphology.shape}")

    assert batch_corrected_transcriptomics.shape[1] == 20, "Transcriptomics data does not have 20 components"
    assert batch_corrected_morphology.shape[1] == 20, "Morphology data does not have 20 components"

    print("Subsetting by batches...")
    adata_tune = subset_by_samples(adata, sample_list=args.samples)
    del adata # save memory
    
    print("Adding transcriptomics and morphology embeddings.")
    adata_tune.obsm["X_pca_transcriptomics"] = batch_corrected_transcriptomics
    adata_tune.obsm["X_pca_morphology"] = batch_corrected_morphology
    print("obsm keys now:", adata_tune.obsm.keys())

    loss_plot_path = None
    if args.loss_plot_filename:
        plot_dir = Path(args.latent_out).parent
        loss_plot_path = plot_dir / "loss_plot" / f"{args.loss_plot_filename}"
        loss_plot_path.parent.mkdir(parents=True, exist_ok=True)
        print(f"Loss plot will be saved to: {loss_plot_path}")
        
    
    print("Calling run_model...")
    if args.dataset == "maynard_human_brain_analysis":
        clustering_method = "bgm"
    elif args.dataset in ["10x_TuPro", "TLS"]:
        clustering_method = "kmeans"
    else:
        raise Exception(f"No clustering method selected for dataset {args.dataset}")
    run_model(
        adata_tune,
        param_path=args.param_file_name_AESTETIK,
        used_obsm_transcriptomics="X_pca_transcriptomics",
        used_obsm_morphology="X_pca_morphology",
        used_obs_sample="sample",
        loss_plot_path=loss_plot_path,
        clustering_method=clustering_method
    )
    print("run_model completed. Extracting AESTETIK latent...")

    latent = adata_tune.obsm["AESTETIK"]
    cluster = adata_tune.obs["AESTETIK_cluster"]
    print(f"Saving AESTETIK latent to: {args.latent_out}, shape: {latent.shape}")
    np.save(args.latent_out, latent)
    np.save(args.cluster_out, cluster)


if __name__ == "__main__":
    main()
