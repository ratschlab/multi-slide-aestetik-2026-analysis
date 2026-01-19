import yaml 

def compute_adata_in_list(wildcards):
    with open(f"config/data/{wildcards.dataset}/info_ablation.yaml") as stream:
        DATASET_INFO_ABLATION = yaml.safe_load(stream)
    return [
        f"data/{wildcards.dataset}/h5ad/{sample}.h5ad"
        for sample in DATASET_INFO_ABLATION["SAMPLE"]
    ]

def compute_metadata_in_list(wildcards):
    with open(f"config/data/{wildcards.dataset}/info_ablation.yaml") as stream:
        DATASET_INFO_ABLATION = yaml.safe_load(stream)
    return [
        f"data/{wildcards.dataset}/meta/{sample}.json"
        for sample in DATASET_INFO_ABLATION["SAMPLE"]
    ]

def compute_aligned_spatial_out_list(wildcards):
    with open(f"config/data/{wildcards.dataset}/info_ablation.yaml") as stream:
        DATASET_INFO_ABLATION = yaml.safe_load(stream)
    return [
        f"results/{wildcards.dataset}/preprocessing/aligned_spatial/{sample}.npy"
        for sample in DATASET_INFO_ABLATION["SAMPLE"]
    ]


rule align_slices_PASTE:
    input:
        adata_in_list = compute_adata_in_list,
        metadata_in_list = compute_metadata_in_list
    output:
        aligned_spatial_out_dir = directory("results/{dataset}/preprocessing/aligned_spatial/")
    params:
        aligned_spatial_out_list = compute_aligned_spatial_out_list
    conda:
        "paste3"
    log:
        "logs/{dataset}/preprocessing/align_slices_PASTE.log"
    shell:
        """
        python -u workflow/scripts/models/GraphST/align_slices.py \
            --adata_in_list {input.adata_in_list} \
            --metadata_in_list {input.metadata_in_list} \
            --dataset {wildcards.dataset} \
            --aligned_spatial_out_list {params.aligned_spatial_out_list} \
            > {log} 2>&1
        """