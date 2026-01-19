import json

rule latent_cluster_GraphST_eval:
    input: 
        aligned_spatial_in_dir = "results/{dataset}/preprocessing/aligned_spatial/",
        param_file = "results/{dataset}/tune/{fold_name}/GraphST/batch_key_{batch_key}/best_params.yaml",
        adata_in_list = lambda wildcards: [
            f"results/{wildcards.dataset}/preprocessing/pre_merge_processing/{sample}.h5ad"
            for sample in wildcards.samples.split('_')
        ]
    output:
        clusters_out = "results/{dataset}/eval/{fold_name}/GraphST/batch_key_{batch_key}/cluster/{samples}.npy",
        latent_out = "results/{dataset}/eval/{fold_name}/GraphST/batch_key_{batch_key}/latent/{samples}.npy"
    params:
        sample_list = lambda wildcards: wildcards.samples.split("_"),
        aligned_spatial_in_list = lambda wildcards: [
            f"results/{wildcards.dataset}/preprocessing/aligned_spatial/{sample}.npy" 
            for sample in wildcards.samples.split('_')
        ]
    conda:
        "GraphST"
    log:
        "logs/{dataset}/eval/{fold_name}/GraphST/batch_key_{batch_key}/cluster/{samples}.log"
    shell:
        """
        python -u workflow/scripts/models/GraphST/run_GraphST.py \
            --param_file {input.param_file} \
            --samples {params.sample_list} \
            --aligned_spatial_in_list {params.aligned_spatial_in_list} \
            --adata_in_list {input.adata_in_list} \
            --clusters_out {output.clusters_out} \
            --latent_out {output.latent_out} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

def compute_clusters_in_list(wildcards):
    eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=eval_samples,
        dataset=wildcards.dataset   
    )
    clusters_in_list = [
        f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/GraphST/batch_key_{wildcards.batch_key}/cluster/{"_".join(samples_group)}.npy"
        for samples_group in samples_group_list
    ]
    return clusters_in_list

def compute_latent_in_list(wildcards):
    eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=eval_samples,
        dataset=wildcards.dataset   
    )
    latent_in_list = [
        f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/GraphST/batch_key_{wildcards.batch_key}/latent/{"_".join(samples_group)}.npy"
        for samples_group in samples_group_list
    ]
    return latent_in_list

def compute_sample_in_list(wildcards):
    eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=eval_samples,
        dataset=wildcards.dataset   
    )
    samples_group_str_list = ["_".join(samples_group) for samples_group in samples_group_list]
    return samples_group_str_list
    
rule score_GraphST_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        clusters_in_list = compute_clusters_in_list,
        latent_in_list = compute_latent_in_list
    output:
        score_out = "results/{dataset}/eval/{fold_name}/GraphST/batch_key_{batch_key}/score.csv"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1],
        sample_in_list = compute_sample_in_list
    log:
        "logs/{dataset}/eval/{fold_name}/GraphST/batch_key_{batch_key}/score.log"
    conda:
        "evaluation-env"
    shell:
        """
        python -u workflow/scripts/evaluating/evaluate_dw.py \
            --adata_in {input.adata_in} \
            --clusters_in_list {input.clusters_in_list} \
            --latent_in_list {input.latent_in_list} \
            --sample_in_list {params.sample_in_list} \
            --score_out {output.score_out} \
            --batch_key {wildcards.batch_key} \
            --eval_samples {params.eval_samples} \
            > {log} 2>&1
        """
  