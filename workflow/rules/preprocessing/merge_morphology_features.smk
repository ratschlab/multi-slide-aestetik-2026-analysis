import yaml 

def compute_adata_in_list(wildcards):
    with open(f"config/data/{wildcards.dataset}/info_ablation.yaml") as stream:
        DATASET_INFO = yaml.safe_load(stream)
    return [
        f"results/{wildcards.dataset}/preprocessing/pre_merge_processing/{wildcards.image_feature_model}/{sample}.h5ad"
        for sample in DATASET_INFO["SAMPLE"]
    ]

rule merge_morphology_features:
    input:
        adata_in_list = compute_adata_in_list
    output:
        morphology_features_out = "results/{dataset}/preprocessing/merging/{image_feature_model}/morphology_features.npy"
    log:
        "logs/{dataset}/preprocessing/merging/merged/{image_feature_model}.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/preprocessing/merge_morphology_features.py \
        --adata_in_list {input.adata_in_list} \
        --morphology_features_out {output.morphology_features_out} \
        --dataset {wildcards.dataset} \
        > {log} 2>&1
        """