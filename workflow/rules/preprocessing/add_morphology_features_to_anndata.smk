rule add_morphology_features_to_anndata:
    input: 
        adata_in = "data/dataset/{dataset}/h5ad/{sample}.h5ad",
        morphology_features_path = "results/{dataset}/preprocessing/image_features/{image_feature_model}/{sample}.npy",
    output:
        adata_out = "results/{dataset}/preprocessing/h5ad_with_morphology/{image_feature_model}/{sample}.h5ad"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/preprocessing/add_morphology_features_to_anndata.py \
        --adata_in {input.adata_in} \
        --morphology_features_path {input.morphology_features_path} \
        --adata_out {output.adata_out}
        """
