import anndata 
import scanpy.external as sce

def run_method(
    adata: anndata.AnnData,
    key: str,
    basis: str = "X_pca",
    adjusted_basis: str = None,
    n_components: int = 15,
    **kwargs
    ):
    
    if adjusted_basis is None:
        adjusted_basis = f"{basis}_scanorama"
    
    adata.obsm[basis] = adata.obsm[basis][:, 0:n_components]

    print(f"[DEBUG] {kwargs}")
    sce.pp.scanorama_integrate(
        adata,
        key=key,
        basis=basis,
        adjusted_basis=adjusted_basis,
        **kwargs
    )