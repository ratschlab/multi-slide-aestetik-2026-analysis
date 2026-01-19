import numpy as np
import random
import torch
import scvi
import matplotlib.pyplot as plt
import scanpy as sc
import os

from pathlib import Path

def run_method(
    adata,
    batch_key,
    categorical_covariate_keys=None,
    n_latent=30,
    random_seed=0,
    loss_plot_path=None,
    n_layers=1
):
    if torch.cuda.is_available():
        os.environ['PYTHONHASHSEED'] = str(random_seed)
        os.environ["CUBLAS_WORKSPACE_CONFIG"] = ":4096:8"

    print(f"Number of hidden layers: {n_layers}")
    # Set seeds
    scvi.settings.seed = random_seed
    torch.manual_seed(random_seed)
    torch.cuda.manual_seed_all(random_seed)
    np.random.seed(random_seed)
    random.seed(random_seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(random_seed)
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False

    # Setup AnnData for scVI
    scvi.model.SCVI.setup_anndata(
        adata,
        batch_key=batch_key,
        categorical_covariate_keys=categorical_covariate_keys,
        layer="counts"
    )

    # Initialize model
    model = scvi.model.SCVI(
        adata, 
        n_latent=n_latent,
        n_layers=n_layers,
        gene_likelihood="zinb")

    # early_stopping_params = {
    #     "early_stopping_patience": 20,
    #     "early_stopping_min_delta": 1e-4
    # }
    
    # Train model
    model.train(
        train_size=0.8,
       early_stopping=True,
       check_val_every_n_epoch=1,
       deterministic=True,
    # **early_stopping_params
    )

    # Save latent representation
    adata.obsm["X_pca_scvi"] = model.get_latent_representation()

# Plot training loss if requested
    if loss_plot_path is not None:
        dir_path = os.path.dirname(loss_plot_path)
        if dir_path != '' and not os.path.exists(dir_path):
            os.makedirs(dir_path)
        plt.plot(model.history["elbo_train"], label="train")
        plt.plot(model.history["elbo_validation"], label="val")
        plt.title("Negative ELBO over training epochs")

        plt.legend()
        plt.savefig(loss_plot_path)
        plt.close()

    return adata
