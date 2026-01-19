import yaml 

# Used the 'inception' branch as the default source to avoid multiple copies of merges.
# Justification: Gene expression matrices are identical across morphology feature extraction models.
def compute_adata_in_list(wildcards):
    with open(f"config/data/{wildcards.dataset}/info_ablation.yaml") as stream:
        DATASET_INFO = yaml.safe_load(stream)
    return [
        f"results/{wildcards.dataset}/preprocessing/pre_merge_processing/inception/{sample}.h5ad"
        for sample in DATASET_INFO["SAMPLE"]
    ]

rule merge:
    input:
        adata_in_list = compute_adata_in_list
    output:
        adata_out = "results/{dataset}/preprocessing/merging/merged.h5ad",
    log:
        "logs/{dataset}/preprocessing/merging/merged.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/preprocessing/merge_adata.py \
        --adata_in_list {input.adata_in_list} \
        --adata_out {output.adata_out} \
        --dataset {wildcards.dataset} \
        > {log} 2>&1
        """