with open(f"config/data/{DATASET}/info_ablation.yaml", "r") as stream:
    DATASET_INFO = yaml.safe_load(stream)

rule pre_merge_processing:
    input:
        adata_in = "data/dataset/{dataset}/h5ad/{sample}.h5ad",
        morphology_features_path = "results/{dataset}/preprocessing/image_features/{image_feature_model}/{sample}.npy",
    output: 
        adata_out = "results/{dataset}/preprocessing/pre_merge_processing/{image_feature_model}/{sample}.h5ad"
    log:
        "logs/{dataset}/preprocessing/pre_merge_processing/{image_feature_model}/{sample}_pre_merge.log"
    params:
        sample_meta_path = "data/dataset/{dataset}/meta/{sample}.json"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/preprocessing/pre_merge_processing.py \
            --adata_in {input.adata_in} \
            --adata_out {output.adata_out} \
            --morphology_features_path {input.morphology_features_path} \
            --sample_meta_path {params.sample_meta_path} \
            > {log} 2>&1
        """
