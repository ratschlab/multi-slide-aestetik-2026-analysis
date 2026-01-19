import json 

rule cluster_GraphST_tune:
    input:
        aligned_spatial_in_dir = "results/{dataset}/preprocessing/aligned_spatial/",
        param_file = "results/tuning/GraphST/params/{param_file_name}.yaml",
        adata_in_list = lambda wildcards: [
            f"results/{wildcards.dataset}/preprocessing/pre_merge_processing/{sample}.h5ad"
            for sample in wildcards.samples.split('_')
        ]
    output:
        clusters_out = "results/{dataset}/tune/{fold_name}/GraphST/batch_key_{batch_key}/cluster/{samples}/{param_file_name}.npy",
        latent_out = "results/{dataset}/tune/{fold_name}/GraphST/batch_key_{batch_key}/latent/{samples}/{param_file_name}.npy"
    params:
        sample_list = lambda wildcards: wildcards.samples.split("_"),
        aligned_spatial_in_list = lambda wildcards: [
            f"results/{wildcards.dataset}/preprocessing/aligned_spatial/{sample}.npy" 
            for sample in wildcards.samples.split('_')
        ]
    conda:
        "GraphST"
    log:
        "logs/{dataset}/tune/{fold_name}/GraphST/batch_key_{batch_key}/cluster/{samples}/{param_file_name}.log"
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


def get_grouping_keys(dataset:str) -> List[str]: 
    if dataset == "maynard_human_brain_analysis":
        return ["DONOR",]
    elif dataset == "10x_TuPro":
        return ["DONOR", "SLIDE"]
    else:
        raise Exception (f"[ERROR] Grouping not defined for {dataset}")

def compute_samples_group_list(grouping_keys, samples: List[str], dataset: str) -> List[List[str]]:
    try:
        groups_dict = dict()
        for sample in samples:
            metadata_path = f"data/dataset/{dataset}/meta/{sample}.json"
            with open(metadata_path, 'r') as stream:
                metadata_dict = json.load(stream)
            groups_key = tuple(metadata_dict[key] for key in grouping_keys)
            if groups_key not in groups_dict:
                groups_dict[groups_key] = []
            groups_dict[groups_key].append(sample)
        group_list = list(groups_dict.values())
        return group_list
    except Exception as e:
        print(f"Exception in get_samples_group_list: {e}")
        raise

def compute_cluster_paths_best_params(wildcards):
    tune_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    param_file_name_GraphST_list = PARAM_FILE_NAMES_DICT["GraphST"]
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=tune_samples,
        dataset=wildcards.dataset
    )
    cluster_paths = [
        f"results/{wildcards.dataset}/tune/{wildcards.fold_name}/GraphST/batch_key_{wildcards.batch_key}/cluster/{'_'.join(samples_group)}/{param_file_name_GraphST}.npy"
        for samples_group in samples_group_list
        for param_file_name_GraphST in param_file_name_GraphST_list
    ]
    return cluster_paths

def compute_latent_paths_best_params(wildcards):
    tune_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    param_file_name_GraphST_list = PARAM_FILE_NAMES_DICT["GraphST"]
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=tune_samples,
        dataset=wildcards.dataset
    )
    latent_paths = [
        f"results/{wildcards.dataset}/tune/{wildcards.fold_name}/GraphST/batch_key_{wildcards.batch_key}/latent/{'_'.join(samples_group)}/{param_file_name_GraphST}.npy"
        for samples_group in samples_group_list
        for param_file_name_GraphST in param_file_name_GraphST_list
    ]
    return latent_paths

rule best_params_GraphST:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        param_dir = "results/tuning/GraphST/params/",
        cluster_paths = compute_cluster_paths_best_params,
        latent_paths = compute_latent_paths_best_params
    output:
        best_params_out = "results/{dataset}/tune/{fold_name}/GraphST/batch_key_{batch_key}/best_params.yaml",
        score_out = "results/{dataset}/tune/{fold_name}/GraphST/batch_key_{batch_key}/score.csv"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/GraphST/batch_key_{batch_key}/best_params.log"
    conda:
        "evaluation-env"
    shell:
        """
        python -u workflow/scripts/tuning/compute_best_params_GraphST.py \
            --adata_in {input.adata_in} \
            --cluster_paths {input.cluster_paths} \
            --latent_paths {input.latent_paths} \
            --param_dir {input.param_dir} \
            --best_params_out {output.best_params_out} \
            --score_out {output.score_out} \
            --batch_key {wildcards.batch_key} \
            --tune_samples {params.tune_samples} \
            > {log} 2>&1
        """

    