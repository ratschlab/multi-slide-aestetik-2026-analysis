import anndata 
import scanpy.external as sce

def run_method(
    adata: anndata.AnnData,
    key,
    basis: str = "X_pca",
    theta: float = 2.0,
    random_state: int = 0,
    n_components: int = 15
    ):
    # Step 1: Preprocess according to docs: 
    adata.obsm[basis] = adata.obsm[basis][:,0:n_components]

    adjusted_basis = f"{basis}_harmony"
    sce.pp.harmony_integrate(
        adata,
        key=key,
        basis=basis,
        adjusted_basis=adjusted_basis,
        theta=theta,
        random_state=random_state,
        max_iter_harmony=50,
        max_iter_kmeans=50
    )