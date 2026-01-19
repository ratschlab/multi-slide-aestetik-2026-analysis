import yaml 
import sys

from pathlib import Path

# Add scripts folder relative to the workflow root directory
sys.path.insert(0, str(Path(workflow.basedir) / "scripts"))

from utils.utils_tuning import construct_param_file_name, generate_parameter_combinations

# Post-merge processing and PCA computation rule
# 1. Subset the AnnData object to tuning samples
# 2. Preprocess transcriptomics data (normalize, log1p, scale, filter cells)
# 3. Compute PCA features for transcriptomics and morphology
rule pmp_tune:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        morphology_features_in = "results/{dataset}/preprocessing/merging/{image_feature_model}/morphology_features.npy"
    output:
        post_merge_processing_morphology_out = "results/{dataset}/tune/{fold_name}/batch_key_{batch_key}/{image_feature_model}/pmp_m.npy"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log: 
        "logs/{dataset}/tune/{fold_name}/batch_key_{batch_key}/{image_feature_model}/pmp.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/preprocessing/post_merge_processing.py \
            --adata_in {input.adata_in} \
            --morphology_features_in {input.morphology_features_in} \
            --samples {params.tune_samples} \
            --post_merge_processing_morphology_out {output.post_merge_processing_morphology_out} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """



# Batch-correcting morphology rule for tuning
# 1. Subset the AnnData object to tuning samples
# 2. Applying batch-integration method on morphology embeddings
rule data_integrate_m_tune:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        post_merge_processing_morphology_in = "results/{dataset}/tune/{fold_name}/batch_key_{batch_key}/{image_feature_model}/pmp_m.npy",
        param_file = "results/tuning/{method_tune}/params/{param_file_name_integration}.yaml"
    output:
        data_integrated_m_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/data_integrated_m/{param_file_name_integration}.npy"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/data_integrate_m/{param_file_name_integration}.log"
    conda:
        lambda wildcards: "scvi-env" if "scvi" in wildcards.method_tune else "integration-env"
    shell:
        """
        if [[ "{wildcards.method_tune}" == *"scvi"* ]]; then
            export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:${{LD_LIBRARY_PATH:-}}
            echo "Updated LD_LIBRARY_PATH for scvi method_tune: $LD_LIBRARY_PATH"
        fi

        python -u workflow/scripts/models/AESTETIK/data_integrate_m.py \
            --adata_in {input.adata_in} \
            --post_merge_processing_morphology_in {input.post_merge_processing_morphology_in} \
            --param_file {input.param_file} \
            --data_integrated_m_out {output.data_integrated_m_out} \
            --samples {params.tune_samples} \
            --method_tune {wildcards.method_tune} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

rule data_integrate_t_tune:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        param_file = "results/tuning/{method_tune}/params/{param_file_name_integration}.yaml"
    output:
        data_integrated_t_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/data_integrated_t/{hvg_num}/{param_file_name_integration}.npy"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/data_integrate_t/{hvg_num}/{param_file_name_integration}.log"
    conda:
        lambda wildcards: "scvi-env" if "scvi" in wildcards.method_tune else "integration-env"
    shell:
        """
        if [[ "{wildcards.method_tune}" == *"scvi"* ]]; then
            export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:${{LD_LIBRARY_PATH:-}}
            echo "Updated LD_LIBRARY_PATH for scvi method_tune: $LD_LIBRARY_PATH"
        fi

        python -u workflow/scripts/models/AESTETIK/data_integrate_t.py \
            --adata_in {input.adata_in} \
            --param_file {input.param_file} \
            --data_integrated_t_out {output.data_integrated_t_out} \
            --samples {params.tune_samples} \
            --method_tune {wildcards.method_tune} \
            --batch_key {wildcards.batch_key} \
            --hvg_num {wildcards.hvg_num} \
            > {log} 2>&1
        """
# Clustering batch-corrected latent representation rule for tuning
# 1. Subset the AnnData object to tuning samples
# 2. clustering
rule cluster_data_integration_tune:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        data_integrated_in = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/data_integrated_{modality}/{param_file_name_integration}.npy"
    output: 
        cluster_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/cluster_{modality}/{param_file_name_integration}.npy"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/cluster_{modality}/{param_file_name_integration}.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/models/cluster.py \
            --adata_in {input.adata_in} \
            --latent_in {input.data_integrated_in} \
            --cluster_out {output.cluster_out} \
            --dataset {wildcards.dataset} \
            --samples {params.tune_samples} \
            > {log} 2>&1
        """

# Selecting best hyperparameters for batch-integration method rule
# 1. Collecting all relevant cluster files
# 2. Choosing hyperparameter combination with selection score (i.e. 0.6*Bio + 0.4*Batch)
def compute_cluster_paths_best_params(wildcards):
    param_file_name_integration_list = sorted(PARAM_FILE_NAMES_ABLATION_DICT[wildcards.method_tune])
    
    cluster_paths = expand(
        "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/cluster_{modality}/{param_file_name_integration}.npy",
        dataset=wildcards.dataset,
        fold_name=wildcards.fold_name,
        batch_key=wildcards.batch_key,
        method_tune=wildcards.method_tune,
        modality=wildcards.modality,
        param_file_name_integration=param_file_name_integration_list
    )
    
    return cluster_paths

def compute_latent_paths_best_params(wildcards):
    param_file_name_integration_list = sorted(PARAM_FILE_NAMES_ABLATION_DICT[wildcards.method_tune])
    
    cluster_paths = expand(
        "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/data_integrated_{modality}/{param_file_name_integration}.npy",
        dataset=wildcards.dataset,
        fold_name=wildcards.fold_name,
        batch_key=wildcards.batch_key,
        method_tune=wildcards.method_tune,
        modality=wildcards.modality,
        param_file_name_integration=param_file_name_integration_list
    )
    
    return cluster_paths


rule best_params_data_integration:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_paths = compute_cluster_paths_best_params,
        latent_paths = compute_latent_paths_best_params,
        param_path_dir = "results/tuning/{method_tune}/params/"
    output:
        best_params_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/best_params_{modality}.yaml",
        score_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/score_{modality}.csv"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0]
    log:
        "logs/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/best_params_{modality}.log"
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

# Applying AESTETIK to batch-corrected transcriptomics and morphology rule
# 1. Subset the AnnData object to tuning samples
# 2. Run AESTETIK on batch-corrected tuning samples

# Defaulting to 3000 hvg 
rule latent_cluster_AESTETIK_tune:
    input: 
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        batch_corrected_transcriptomics_in = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/data_integrated_t/{hvg_num}/{param_file_name_integration}.npy",
        batch_corrected_morphology_in = "results/{dataset}/tune/{fold_name}/harmony/batch_key_{batch_key}/{image_feature_model}/data_integrated_m/theta_2.npy",
        param_file_name_AESTETIK = "results/tuning/AESTETIK/params/{param_file_name_AESTETIK}.yaml"
    output:
        latent_out  = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/latent/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
        cluster_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/cluster/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0],
        loss_plot_filename = "{param_file_name_integration}-{param_file_name_AESTETIK}.png"
    conda:
        "aestetik-dev"
    log:
        "logs/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/latent_cluster/{param_file_name_integration}-{param_file_name_AESTETIK}.log"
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

# Selecting best hyperparameters for batch-integration methods + AESTETIK rule
# 1. Collecting all relevant cluster files
# 2. Choosing hyperparameter combination with highest mean ARI score
def compute_cluster_paths_best_params_AESTETIK(wildcards):
    param_file_name_integration_list = PARAM_FILE_NAMES_ABLATION_DICT[wildcards.method_tune]
    param_file_name_AESTETIK_list = PARAM_FILE_NAMES_ABLATION_DICT[wildcards.model_tune]
    cluster_paths = expand(
        "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/cluster/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
        dataset = wildcards.dataset,
        hvg_num = wildcards.hvg_num,
        fold_name = wildcards.fold_name,
        method_tune = wildcards.method_tune,
        param_file_name_integration = param_file_name_integration_list,
        param_file_name_AESTETIK = param_file_name_AESTETIK_list,
        batch_key = wildcards.batch_key,
        image_feature_model = wildcards.image_feature_model
    )
    return cluster_paths

def compute_latent_paths_best_params_AESTETIK(wildcards):
    param_file_name_integration_list = PARAM_FILE_NAMES_ABLATION_DICT[wildcards.method_tune]
    param_file_name_AESTETIK_list = PARAM_FILE_NAMES_ABLATION_DICT[wildcards.model_tune]
    latent_paths = expand(
        "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/latent/{param_file_name_integration}-{param_file_name_AESTETIK}.npy",
        dataset = wildcards.dataset,
        hvg_num = wildcards.hvg_num,
        fold_name = wildcards.fold_name,
        method_tune = wildcards.method_tune,
        param_file_name_integration = param_file_name_integration_list,
        param_file_name_AESTETIK = param_file_name_AESTETIK_list,
        batch_key = wildcards.batch_key,
        image_feature_model = wildcards.image_feature_model
    )
    return latent_paths

rule best_params_AESTETIK:
    input: 
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_paths = compute_cluster_paths_best_params_AESTETIK,
        latent_paths = compute_latent_paths_best_params_AESTETIK,  
        param_data_integration_path_dir = "results/tuning/{method_tune}/params/"
    output:
        best_params_data_integration_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/best_params_data_integration.yaml",
        best_params_AESTETIK_out  = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/best_params_AESTETIK.yaml",
        score_out = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/score.csv"
    params:
        tune_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][0],
    conda:
        "evaluation-env"
    log:
        "logs/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/best_params.log"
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
