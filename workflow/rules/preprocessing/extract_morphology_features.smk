rule extract_morphology_features:
    input:
        adata_in = "data/dataset/{dataset}/h5ad/{sample}.h5ad",
        json_path = "data/dataset/{dataset}/meta/{sample}.json",
        img_path = "data/dataset/{dataset}/image/{sample}.tif",
    output: 
        features_out = "results/{dataset}/preprocessing/image_features/{image_feature_model}/{sample}.npy",
    log:
        "logs/{dataset}/preprocessing/extract_morphology_features/{image_feature_model}/{sample}.log"
    conda:
        "feature_extraction-env"
    shell:
        """
        python -u workflow/scripts/preprocessing/extract_morphology_features.py \
            --adata_in {input.adata_in} \
            --json_path {input.json_path} \
            --img_path {input.img_path} \
            --features_out {output.features_out} \
            --image_feature_model {wildcards.image_feature_model} \
            > {log} 2>&1
        """
