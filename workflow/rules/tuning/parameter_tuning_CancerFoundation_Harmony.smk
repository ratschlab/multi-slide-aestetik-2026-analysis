ruleorder: best_params_CancerFoundation_AESTETIK > best_params_CancerFoundation_Harmony

rule latent_CancerFoundation_Harmony_uncorrected_tune:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        model_dir = "data/models/CancerFoundation/assets"
    output:
        latent_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_uncorrected.npy",
        embedding_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/embedding_uncorrected.npy"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_uncorrected.log"
    conda:
        "cancerfoundation"
    shell:
        """
        export PYTHONPATH=/cluster/work/grlab/projects/projects2025-bsc-thesis-multi-slide-st-rep/CancerFoundation:/cluster/work/grlab/projects/projects2025-bsc-thesis-multi-slide-st-rep/projects/04_data_integration_benchmarking/projects2025-bsc-thesis-multi-slide-st-rep/workflow/scripts
        python -u workflow/scripts/models/CancerFoundation/run_CancerFoundation.py \
            --adata_in {input.adata_in} \
            --samples {params.tune_samples} \
            --model_dir {input.model_dir} \
            --latent_out {output.latent_out} \
            --embedding_out {output.embedding_out} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

rule latent_CancerFoundation_Harmony_corrected_tune: 
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        latent_uncorrected_in = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_uncorrected.npy",
        param_file = "results/tuning/harmony/params/{param_file_name_integration}.yaml"
    output:
        latent_corrected_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_corrected/{param_file_name_integration}.npy"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_corrected/{param_file_name_integration}.log"
    conda:
        "integration-env"
    shell:
        """
        python -u workflow/scripts/models/CancerFoundation/batch_correct_harmony.py \
            --adata_in {input.adata_in} \
            --param_file {input.param_file} \
            --latent_uncorrected_in {input.latent_uncorrected_in} \
            --latent_corrected_out {output.latent_corrected_out} \
            --samples {params.tune_samples} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

rule cluster_CancerFoundation_Harmony_corrected_tune:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        latent_corrected_in = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_corrected/{param_file_name_integration}.npy"
    output: 
        cluster_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/cluster/{param_file_name_integration}.npy" 
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/cluster/{param_file_name_integration}.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/models/cluster.py \
            --adata_in {input.adata_in} \
            --latent_in {input.latent_corrected_in} \
            --cluster_out {output.cluster_out} \
            --dataset {wildcards.dataset} \
            --samples {params.tune_samples} \
            > {log} 2>&1
        """
def compute_cluster_paths_best_params_CancerFoundation_Harmony(wildcards):
    param_file_name_integration_list = sorted(PARAM_FILE_NAMES_ABLATION_DICT["harmony"])
    cluster_paths = expand(
        "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/cluster/{param_file_name_integration}.npy",
        dataset=wildcards.dataset,
        fold_name=wildcards.fold_name,
        batch_key=wildcards.batch_key,
        param_file_name_integration=param_file_name_integration_list
    )
    return cluster_paths 

def compute_latent_paths_best_params_CancerFoundation_Harmony(wildcards):
    param_file_name_integration_list = sorted(PARAM_FILE_NAMES_ABLATION_DICT["harmony"])
    latent_paths = expand(
        "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_corrected/{param_file_name_integration}.npy",
        dataset=wildcards.dataset,
        fold_name=wildcards.fold_name,
        batch_key=wildcards.batch_key,
        param_file_name_integration=param_file_name_integration_list
    )
    return latent_paths 

rule best_params_CancerFoundation_Harmony:
    input: 
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_paths = compute_cluster_paths_best_params_CancerFoundation_Harmony,
        latent_paths = compute_latent_paths_best_params_CancerFoundation_Harmony,  
        param_path_dir = "results/tuning/harmony/params/"
    output:
        best_params_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/best_params.yaml",
        score_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/score.csv"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/best_params.log"  
    conda:
        "evaluation-env"
    shell:
        """
        python -u workflow/scripts/tuning/compute_best_params_data_integration.py \
            --adata_in {input.adata_in} \
            --cluster_paths {input.cluster_paths} \
            --latent_paths {input.latent_paths} \
            --param_path_dir {input.param_path_dir} \
            --samples {params.tune_samples} \
            --best_params_out {output.best_params_out} \
            --score_out {output.score_out} \
            --batch_key {wildcards.batch_key} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1        
        """      
#=====================================================================#
#                               AESTETIK                              #
#=====================================================================#

rule latent_cluster_CancerFoundation_AESTETIK_tune:
    input: 
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        batch_corrected_morphology_in = "results/{dataset}/tune/{fold_name}/harmony/batch_key_{batch_key}/inception/data_integrated_m/theta_2.npy",
        batch_corrected_transcriptomics_in = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent_corrected/{param_file_name_integration}.npy",
        param_file_name_AESTETIK = "results/tuning/AESTETIK/params/{param_file_name_AESTETIK}.yaml"
    output:
        latent_out  = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/latent/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
        cluster_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/cluster/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0],
        loss_plot_filename = "{param_file_name_integration}-{param_file_name_AESTETIK}.png"
    conda:
        "aestetik-dev"
    log:
        "logs/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/latent_cluster/{param_file_name_integration}-{param_file_name_AESTETIK}.log"
    shell:
        """
        python -u workflow/scripts/models/AESTETIK/run_AESTETIK.py \
            --adata_in {input.adata_in} \
            --batch_corrected_transcriptomics_in {input.batch_corrected_transcriptomics_in} \
            --batch_corrected_morphology_in {input.batch_corrected_morphology_in} \
            --latent_out {output.latent_out} \
            --cluster_out {output.cluster_out} \
            --param_file_name_AESTETIK {input.param_file_name_AESTETIK} \
            --samples {params.tune_samples} \
            --loss_plot_filename {params.loss_plot_filename} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """

def compute_cluster_paths_best_params_CancerFoundation_AESTETIK(wildcards):
    param_file_name_integration_list = PARAM_FILE_NAMES_ABLATION_DICT["harmony"]
    param_file_name_AESTETIK_list = PARAM_FILE_NAMES_ABLATION_DICT[wildcards.model_tune]
    cluster_paths = expand(
        "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/cluster/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
        dataset = wildcards.dataset,
        fold_name = wildcards.fold_name,
        param_file_name_integration = param_file_name_integration_list,
        param_file_name_AESTETIK = param_file_name_AESTETIK_list,
        batch_key = wildcards.batch_key
    )
    return cluster_paths

def compute_latent_paths_best_params_CancerFoundation_AESTETIK(wildcards):
    param_file_name_integration_list = PARAM_FILE_NAMES_ABLATION_DICT["harmony"]
    param_file_name_AESTETIK_list = PARAM_FILE_NAMES_ABLATION_DICT[wildcards.model_tune]
    latent_paths = expand(
        "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/latent/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
        dataset = wildcards.dataset,
        fold_name = wildcards.fold_name,
        param_file_name_integration = param_file_name_integration_list,
        param_file_name_AESTETIK = param_file_name_AESTETIK_list,
        batch_key = wildcards.batch_key
    )
    return latent_paths

rule best_params_CancerFoundation_AESTETIK:
    input: 
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_paths = compute_cluster_paths_best_params_CancerFoundation_AESTETIK,
        latent_paths = compute_latent_paths_best_params_CancerFoundation_AESTETIK,  
        param_data_integration_path_dir = "results/tuning/harmony/params/"
    output:
        best_params_data_integration_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/best_params_data_integration.yaml",
        best_params_AESTETIK_out  = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/best_params_AESTETIK.yaml",
        score_out = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/score.csv"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0],
    conda:
        "evaluation-env"
    log:
        "logs/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/best_params.log"
    shell:
        """
        python -u workflow/scripts/tuning/compute_best_params_AESTETIK.py \
            --adata_in {input.adata_in} \
            --cluster_paths {input.cluster_paths} \
            --latent_paths {input.latent_paths} \
            --samples {params.tune_samples} \
            --batch_key {wildcards.batch_key} \
            --param_data_integration_path_dir {input.param_data_integration_path_dir} \
            --best_params_data_integration_out {output.best_params_data_integration_out} \
            --best_params_AESTETIK_out {output.best_params_AESTETIK_out} \
            --score_out {output.score_out} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """
