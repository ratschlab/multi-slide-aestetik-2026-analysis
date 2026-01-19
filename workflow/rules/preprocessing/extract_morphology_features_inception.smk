rule extract_morphology_features_inception:
    input:
        adata_in = "data/dataset/{dataset}/h5ad/{sample}.h5ad",
        json_path = "data/dataset/{dataset}/meta/{sample}.json",
        img_path = "data/dataset/{dataset}/image/{sample}.tif",
    output: 
        features_out = "results/{dataset}/preprocessing/image_features/{sample}.npy",
    conda:
        "aestetik-benchmark"
    shell:
        """
        python -u workflow/scripts/preprocessing/extract_morphology_features_inception.py \
            --adata_in {input.adata_in} \
            --json_path {input.json_path} \
            --img_path {input.img_path} \
            --features_out {output.features_out}
        """
