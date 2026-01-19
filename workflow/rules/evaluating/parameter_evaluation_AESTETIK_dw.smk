ruleorder: data_integrate_t_AESTETIK_eval_dw > data_integrate_t_eval_dw
# ruleorder: score_AESTETIK_eval > score_data_integration_eval_dw
import yaml 
import sys

from pathlib import Path

# Add scripts folder relative to the workflow root directory
sys.path.insert(0, str(Path(workflow.basedir) / "scripts"))

from utils.utils_evaluating import (
    get_grouping_keys,
    compute_samples_group_list
)


rule pmp_eval_dw:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        morphology_features_in = "results/{dataset}/preprocessing/merging/{image_feature_model}/morphology_features.npy"
    output:
        post_merge_processing_morphology_out = "results/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{image_feature_model}/{samples}/pmp_m.npy"
    params:
        sample_list=lambda wildcards: wildcards.samples.split("_")
    log: 
        "logs/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{image_feature_model}/{samples}/pmp.log"
    conda:
        "aestetik-dev"
    shell:
        """
        echo "Starting job at $(date)" > {log}
        python -u workflow/scripts/preprocessing/post_merge_processing.py \
            --adata_in {input.adata_in} \
            --morphology_features_in {input.morphology_features_in} \
            --samples {params.sample_list} \
            --post_merge_processing_morphology_out {output.post_merge_processing_morphology_out} \
            --batch_key {wildcards.batch_key} \
            >> {log} 2>&1
        """
#=====================================================================#
#                     Data integration methods                       #
#=====================================================================#

# Batch-correcting transcriptomics rule for evaluation
# 1. Subset the AnnData object to tuning samples
# 2. Applying batch-integration method
rule data_integrate_t_eval_dw:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        param_file = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/best_params_t.yaml"
    output:
        data_integrated_t_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{samples}/data_integrated_t.npy"
    params:
        sample_list=lambda wildcards: wildcards.samples.split("_")
    wildcard_constraints:
        batch_key="[^/]+"
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{samples}/data_integrate_t.log"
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
            --samples {params.sample_list} \
            --method_tune {wildcards.method_tune} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """
# # Batch-correcting morphology rule for tuning
# # 1. Subset the AnnData object to tuning samples
# # 2. Applying batch-integration method on morphology embeddings
# rule data_integrate_m_eval_dw:
#     input:
#         adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
#         post_merge_processing_morphology_in = "results/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{samples}/pmp_m.npy",
#         param_file = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/best_params_m.yaml"
#     output:
#         data_integrated_m_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{samples}/data_integrated_m.npy"
#     params:
#         sample_list=lambda wildcards: wildcards.samples.split("_")
#     log:
#         "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{samples}/data_integrate_m.log"
#     conda:
#         lambda wildcards: "scvi-env" if "scvi" in wildcards.method_tune else "integration-env"
#     shell:
#         """
#         if [[ "{wildcards.method_tune}" == *"scvi"* ]]; then
#             export LD_LIBRARY_PATH=$CONDA_PREFIX/lib:${{LD_LIBRARY_PATH:-}}
#             echo "Updated LD_LIBRARY_PATH for scvi method_tune: $LD_LIBRARY_PATH"
#         fi
#         python -u workflow/scripts/models/AESTETIK/data_integrate_m.py \
#             --adata_in {input.adata_in} \
#             --post_merge_processing_morphology_in {input.post_merge_processing_morphology_in} \
#             --param_file {input.param_file} \
#             --data_integrated_m_out {output.data_integrated_m_out} \
#             --samples {params.sample_list} \
#             --method_tune {wildcards.method_tune} \
#             --batch_key {wildcards.batch_key} \
#             > {log} 2>&1
#         """

# Clustering batch-corrected latent representation rule for evaluation
# 1. Subset the AnnData object to tuning samples
# 2. Applying bgm clustering with k-means++ initialization
rule cluster_data_integration_eval_dw:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        data_integrated_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{samples}/data_integrated_{modality}.npy"
    output:
        cluster_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{samples}/cluster_{modality}.npy"
    params:
        sample_list=lambda wildcards: wildcards.samples.split("_")
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{samples}/cluster_{modality}.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/models/cluster.py \
            --adata_in {input.adata_in} \
            --latent_in {input.data_integrated_in} \
            --cluster_out {output.cluster_out} \
            --samples {params.sample_list} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """

def compute_clusters_in_list_integration(wildcards):
    eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=eval_samples,
        dataset=wildcards.dataset   
    )
    clusters_in_list = [
        f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/{"_".join(samples_group)}/cluster_{wildcards.modality}.npy"
        for samples_group in samples_group_list
    ]
    return clusters_in_list

def compute_latent_in_list_integration(wildcards):
    eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=eval_samples,
        dataset=wildcards.dataset   
    )
    latent_in_list = [
        f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/{"_".join(samples_group)}/data_integrated_{wildcards.modality}.npy"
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

rule score_data_integration_eval_dw:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        clusters_in_list = compute_clusters_in_list_integration,
        latent_in_list = compute_latent_in_list_integration
    output:
        score_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/score_{modality}.csv"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1],
        sample_in_list = compute_sample_in_list
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/score_{modality}.log"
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

#=====================================================================#
#                               AESTETIK                              #
#=====================================================================#

# By default hvg 3000
rule data_integrate_t_AESTETIK_eval_dw:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        param_file = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/best_params_data_integration.yaml"
    output:
        data_integrated_t_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{samples}/{hvg_num}/data_integrated_t.npy"
    params:
        sample_list = lambda wildcards: " ".join(wildcards.samples.split("_"))
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{image_feature_model}/{model_tune}/{samples}/{hvg_num}/data_integrate_t.log"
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
            --samples {params.sample_list} \
            --method_tune {wildcards.method_tune} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1        
        """  

rule data_integrate_m_AESTETIK_eval_dw:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        post_merge_processing_morphology_in = "results/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{image_feature_model}/{samples}/pmp_m.npy",
        param_file = "results/tuning/harmony/params/theta_2.yaml"
    output:
        data_integrated_m_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{samples}/data_integrated_m.npy"
    params:
        sample_list=lambda wildcards: wildcards.samples.split("_")
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{samples}/data_integrate_m.log"
    conda:
        "integration-env"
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
            --samples {params.sample_list} \
            --method_tune harmony \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1        
        """   

# rule AESTETIK_cluster_t_prior_eval:
#     input: 
#         adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
#         batch_corrected_transcriptomics_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/{samples}/data_integrated_t.npy"
#     output:
#         cluster_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/{samples}/cluster_t_prior.npy"
#     params: 
#         sample_list=lambda wildcards: wildcards.samples.split("_")
#     conda:
#         "aestetik-dev"
#     log:
#         "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/{samples}/cluster_t_prior.log"    
#     shell:
#         """
#         python -u workflow/scripts/models/cluster.py \
#             --adata_in {input.adata_in} \
#             --latent_in {input.batch_corrected_transcriptomics_in} \
#             --cluster_out {output.cluster_out} \
#             --samples {params.sample_list} \
#             --dataset {wildcards.dataset} \
#             > {log} 2>&1
#         """  

# rule AESTETIK_cluster_m_prior_eval:
#     input: 
#         adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
#         batch_corrected_transcriptomics_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/{samples}/data_integrated_m.npy"
#     output:
#         cluster_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/{samples}/cluster_m_prior.npy"
#     params: 
#         sample_list=lambda wildcards: wildcards.samples.split("_")
#     conda:
#         "aestetik-dev"
#     log:
#         "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/{samples}/cluster_m_prior.log"    
#     shell:
#         """
#         python -u workflow/scripts/models/cluster.py \
#             --adata_in {input.adata_in} \
#             --latent_in {input.batch_corrected_transcriptomics_in} \
#             --cluster_out {output.cluster_out} \
#             --samples {params.sample_list} \
#             --dataset {wildcards.dataset} \
#             > {log} 2>&1
#         """  

rule latent_cluster_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        batch_corrected_transcriptomics_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{samples}/{hvg_num}/data_integrated_t.npy",
        batch_corrected_morphology_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{samples}/data_integrated_m.npy",
        param_file_name_AESTETIK = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/best_params_AESTETIK.yaml"
    output:
        latent_out  = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/{samples}/latent.npy",
        cluster_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/{samples}/cluster.npy",
    params:
        sample_list=lambda wildcards: wildcards.samples.split("_"),
        loss_plot_filename = "{method_tune}-{model_tune}.png"
    conda:
        "aestetik-dev"
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/{samples}/latent_cluster.log"
    shell:
        """
        python -u workflow/scripts/models/AESTETIK/run_AESTETIK.py \
            --adata_in {input.adata_in} \
            --batch_corrected_transcriptomics_in {input.batch_corrected_transcriptomics_in} \
            --batch_corrected_morphology_in {input.batch_corrected_morphology_in} \
            --latent_out {output.latent_out} \
            --cluster_out {output.cluster_out} \
            --param_file_name_AESTETIK {input.param_file_name_AESTETIK} \
            --samples {params.sample_list} \
            --loss_plot_filename {params.loss_plot_filename} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """

def compute_clusters_in_list_AESTETIK(wildcards):
    eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=eval_samples,
        dataset=wildcards.dataset   
    )
    clusters_in_list = [
        f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/{wildcards.image_feature_model}/{wildcards.hvg_num}/AESTETIK/{wildcards.model_tune}/{"_".join(samples_group)}/cluster.npy"
        for samples_group in samples_group_list
    ]
    return clusters_in_list

def compute_latent_in_list_AESTETIK(wildcards):
    eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    grouping_keys = get_grouping_keys(wildcards.dataset)
    samples_group_list = compute_samples_group_list(
        grouping_keys=grouping_keys,
        samples=eval_samples,
        dataset=wildcards.dataset   
    )
    latent_in_list = [
        f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/{wildcards.image_feature_model}/{wildcards.hvg_num}/AESTETIK/{wildcards.model_tune}/{"_".join(samples_group)}/latent.npy"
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
    
rule score_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        clusters_in_list = compute_clusters_in_list_AESTETIK,
        latent_in_list = compute_latent_in_list_AESTETIK
    output:
        score_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/score.csv"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1],
        sample_in_list = compute_sample_in_list
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/score.log"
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

# def compute_latent_in_list_AESTETIK_prior(wildcards):
#     eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
#     grouping_keys = get_grouping_keys(wildcards.dataset)
#     samples_group_list = compute_samples_group_list(
#         grouping_keys=grouping_keys,
#         samples=eval_samples,
#         dataset=wildcards.dataset   
#     )
#     latent_in_list = [
#         f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/AESTETIK/{wildcards.model_tune}/{"_".join(samples_group)}/data_integrated_t.npy"
#         for samples_group in samples_group_list
#     ]
#     return latent_in_list

# def compute_clusters_in_list_AESTETIK_prior(wildcards):
#     eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
#     grouping_keys = get_grouping_keys(wildcards.dataset)
#     samples_group_list = compute_samples_group_list(
#         grouping_keys=grouping_keys,
#         samples=eval_samples,
#         dataset=wildcards.dataset   
#     )
#     clusters_in_list = [
#         f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/AESTETIK/{wildcards.model_tune}/{"_".join(samples_group)}/cluster_t_prior.npy"
#         for samples_group in samples_group_list
#     ]
#     return clusters_in_list

# rule score_AESTETIK_prior_eval:
#     input:
#         adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
#         latent_in_list = compute_latent_in_list_AESTETIK_prior,
#         clusters_in_list = compute_clusters_in_list_AESTETIK_prior 
#     output: 
#         score_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/score_prior.csv"
#     params:
#         eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1],
#         sample_in_list = compute_sample_in_list
#     log:
#         "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/score_prior.log"
#     conda:
#         "evaluation-env"
#     shell:
#         """
#         python -u workflow/scripts/evaluating/evaluate_dw.py \
#             --adata_in {input.adata_in} \
#             --clusters_in_list {input.clusters_in_list} \
#             --latent_in_list {input.latent_in_list} \
#             --sample_in_list {params.sample_in_list} \
#             --score_out {output.score_out} \
#             --batch_key {wildcards.batch_key} \
#             --eval_samples {params.eval_samples} \
#             > {log} 2>&1
#         """

# def compute_latent_in_list_AESTETIK_prior_m(wildcards):
#     eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
#     grouping_keys = get_grouping_keys(wildcards.dataset)
#     samples_group_list = compute_samples_group_list(
#         grouping_keys=grouping_keys,
#         samples=eval_samples,
#         dataset=wildcards.dataset   
#     )
#     latent_in_list = [
#         f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/AESTETIK/{wildcards.model_tune}/{"_".join(samples_group)}/data_integrated_m.npy"
#         for samples_group in samples_group_list
#     ]
#     return latent_in_list

# def compute_clusters_in_list_AESTETIK_prior_m(wildcards):
#     eval_samples = CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
#     grouping_keys = get_grouping_keys(wildcards.dataset)
#     samples_group_list = compute_samples_group_list(
#         grouping_keys=grouping_keys,
#         samples=eval_samples,
#         dataset=wildcards.dataset   
#     )
#     clusters_in_list = [
#         f"results/{wildcards.dataset}/eval/{wildcards.fold_name}/{wildcards.method_tune}/batch_key_{wildcards.batch_key}/AESTETIK/{wildcards.model_tune}/{"_".join(samples_group)}/cluster_m_prior.npy"
#         for samples_group in samples_group_list
#     ]
#     return clusters_in_list

# rule score_AESTETIK_prior_m_eval:
#     input:
#         adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
#         latent_in_list = compute_latent_in_list_AESTETIK_prior_m,
#         clusters_in_list = compute_clusters_in_list_AESTETIK_prior_m 
#     output: 
#         score_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/score_prior_m.csv"
#     params:
#         eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1],
#         sample_in_list = compute_sample_in_list
#     log:
#         "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/score_prior_m.log"
#     conda:
#         "evaluation-env"
#     shell:
#         """
#         python -u workflow/scripts/evaluating/evaluate_dw.py \
#             --adata_in {input.adata_in} \
#             --clusters_in_list {input.clusters_in_list} \
#             --latent_in_list {input.latent_in_list} \
#             --sample_in_list {params.sample_in_list} \
#             --score_out {output.score_out} \
#             --batch_key {wildcards.batch_key} \
#             --eval_samples {params.eval_samples} \
#             > {log} 2>&1
#         """