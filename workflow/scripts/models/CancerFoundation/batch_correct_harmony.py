import argparse
import yaml
import anndata
import sys
import numpy as np
import scanpy as sc

from pathlib import Path

# Add workflow/scripts for module searching
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from utils.utils_tuning import subset_by_samples
import models.AESTETIK.data_integration_methods.run_harmony as run_harmony

def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--adata_in",
        required=True
    )
    parser.add_argument(
        "--param_file",
        required=True
    )
    parser.add_argument(
        "--latent_uncorrected_in",
        required=True
    )
    parser.add_argument(
        "--latent_corrected_out",
        required=True
    )
    parser.add_argument(
        "--samples",
        nargs='+',
        required=True
    )
    parser.add_argument(
        "--batch_key",
        required=True
    )
    return parser.parse_args()

if __name__ == "__main__":
    args = parse_args()
    
    # Load AnnData object
    adata = anndata.read_h5ad(args.adata_in)
    # X_pca_transcriptomics = np.load(args.post_merge_processing_transcriptomics_in)
    
    # Subset AnnData object to samples
    print(f"[DEBUG] Samples: {args.samples}")

    adata_tune = subset_by_samples(adata, args.samples)
    del adata

    # Load latent embedding
    latent = np.load(args.latent_uncorrected_in)
    adata_tune.obsm["latent"] = latent

    with open(args.param_file) as stream:
        params = yaml.safe_load(stream)

    run_harmony.run_method(
        adata_tune,
        basis="latent",
        key=args.batch_key,
        **params,
        n_components=20
    )

    latent_rep = adata_tune.obsm["latent_harmony"]
    np.save(args.latent_corrected_out, latent_rep)
    print("[DEBUG] Successfully stored batch-corrected latent representation")