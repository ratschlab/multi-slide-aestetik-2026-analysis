import argparse
import yaml
import anndata
import sys
import numpy as np

from pathlib import Path

# Add workflow/scripts for module searching
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from utils.utils_tuning import subset_by_samples
import models.AESTETIK.data_integration_methods.run_harmony as run_harmony
import models.AESTETIK.data_integration_methods.run_scanorama as run_scanorama


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--adata_in",
        required=True
    )
    parser.add_argument(
        "--post_merge_processing_morphology_in",
        required=True,
    )
    parser.add_argument(
        "--param_file",
        required=True
    )
    parser.add_argument(
        "--data_integrated_m_out",
        required=True
    )
    parser.add_argument(
        "--samples",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--method_tune",
        required=True
    )
    parser.add_argument(
        "--batch_key",
        required=True
    )
    return parser.parse_args()

def compute_latent(
    adata:anndata.AnnData,
    param_file: str,
    method_tune: str,
    batch_key: str):

    with open(param_file) as stream:
        params = yaml.safe_load(stream)
    print("[DEBUG] Successfully loaded parameter file")

    if "harmony" in method_tune:
        run_harmony.run_method(
            adata,
            key=batch_key,
            **params,
            n_components=20,
            basis="X_pca_morphology"
        )
    elif "scvi" in method_tune:
        raise Exception("Todo: not implemented yet")
    elif "scanorama" in method_tune:
        run_scanorama.run_method(
            adata,
            key=batch_key,
            n_components=20,
            **params,
            basis="X_pca_morphology"
        )
    elif method_tune == "unintegrated":
        adata.obsm["X_pca_morphology_unintegrated"] = adata.obsm["X_pca_morphology"]
    return adata
    
if __name__ == "__main__":
    args = parse_args()
    
    # Load AnnData object
    adata = anndata.read_h5ad(args.adata_in)
    X_pca_morphology = np.load(args.post_merge_processing_morphology_in)
    print("[DEBUG] Successfully loaded AnnData object.")

    # Subset AnnData object to samples
    adata_tune = subset_by_samples(adata, args.samples)
    del adata # save memory
    print("[DEBUG] Successfully subsetted AnnData object")

    adata_tune.obsm["X_pca_morphology"] = X_pca_morphology
    print("[DEBUG] Successfully added uncorrected morphology embedding to AnnData object")

    # Compute batch-corrected morphology embeddings
    adata_tune = compute_latent(
        adata_tune,
        param_file=args.param_file,
        method_tune=args.method_tune,
        batch_key=args.batch_key
    )
    print("[DEBUG] Successfully computed batch-corrected morphology embeddings")

    # Store batch-corrected morphology in an .npy file
    latent_rep_key = f"X_pca_morphology_{args.method_tune}"
    latent_rep = adata_tune.obsm[latent_rep_key]
    np.save(args.data_integrated_m_out, latent_rep)
    print(f"[DEBUG] Successfully stored batch-corrected morphology embeddings in {args.data_integrated_m_out}")

