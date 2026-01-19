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
import models.AESTETIK.data_integration_methods.run_scvi as run_scvi
import models.AESTETIK.data_integration_methods.run_scanorama as run_scanorama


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
        "--data_integrated_t_out",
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
    # We always use 3000
    parser.add_argument(
        "--hvg_num",
        type=int,
        default=3000
    )
    return parser.parse_args()


def preprocess_compute_latent(
    adata:anndata.AnnData,
    data_integrated_t_out: str,
    param_file: str,
    method_tune: str,
    batch_key: str):
    if param_file: 
        with open(param_file) as stream:
            params = yaml.safe_load(stream)
    else:
        params = {}

    if "harmony" in method_tune:
        sc.pp.pca(adata, n_comps=20)
        run_harmony.run_method(
            adata,
            key=batch_key,
            **params,
            n_components=20
        )
    elif "scvi" in method_tune:
        param_file_name = Path(param_file).stem
        plot_dir = Path(data_integrated_t_out).parent
        loss_plot_path = plot_dir / "loss_plot" / f"{param_file_name}.png"
        print(f"[DEBUG]: loss_plot_path = {loss_plot_path}")

        categorical_covariate_keys = []
        for key in ["batch", "sample", "slide"]:
            if key != batch_key and key in adata.obs and adata.obs[key].nunique() > 1:
                categorical_covariate_keys.append(key)
        
        print(f"[DEBUG] batch key: {batch_key}")
        print(f"[DEBUG] categorical covariate keys: {categorical_covariate_keys}")
        run_scvi.run_method(
            adata,
            batch_key=batch_key,
            categorical_covariate_keys=categorical_covariate_keys,
            n_latent=20,
            **params,
            loss_plot_path=str(loss_plot_path),
        )
    elif "scanorama" in method_tune:
        sc.pp.pca(adata, n_comps=20)
        run_scanorama.run_method(
            adata,
            key=batch_key,
            n_components=20,
            **params
            )
    elif method_tune == "unintegrated":
        sc.pp.pca(adata, n_comps=20)
        adata.obsm["X_pca_unintegrated"] = adata.obsm["X_pca"]

    return adata

if __name__ == "__main__":
    args = parse_args()
    
    # Load AnnData object
    adata = anndata.read_h5ad(args.adata_in)
    # X_pca_transcriptomics = np.load(args.post_merge_processing_transcriptomics_in)
    
    # Subset AnnData object to samples
    print(f"[DEBUG] Samples: {args.samples}")

    adata_tune = subset_by_samples(adata, args.samples)
    del adata

    # Data preprocessing
    # original: hvg_num = 3000
    sc.pp.filter_genes(adata_tune, min_cells=10)
    sc.pp.highly_variable_genes(
        adata_tune,
        n_top_genes=args.hvg_num,
        flavor="seurat_v3",
        layer="counts",
        subset=True,
        batch_key=args.batch_key,
    )
    adata_tune.X = adata_tune.layers["counts"].copy()
    sc.pp.normalize_total(adata_tune, target_sum=1e4)
    sc.pp.log1p(adata_tune)
    sc.pp.scale(adata_tune)

    print(f"[DEBUG] Using batch_key = {args.batch_key}")
    # Compute batch-corrected transcriptomics
    adata_tune = preprocess_compute_latent(
        adata_tune,
        param_file=args.param_file,
        method_tune=args.method_tune,
        data_integrated_t_out=args.data_integrated_t_out,
        batch_key=args.batch_key
    )
    
    # Store batch-corrected transcriptomics in an .npy file
    latent_rep_key = f"X_pca_{args.method_tune}"

    latent_rep = adata_tune.obsm[latent_rep_key]
    np.save(args.data_integrated_t_out, latent_rep)
    print("[DEBUG] Successfully stored batch-corrected latent representation")
