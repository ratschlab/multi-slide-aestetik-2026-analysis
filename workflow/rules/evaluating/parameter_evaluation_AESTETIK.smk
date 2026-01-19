# ruleorder: score_AESTETIK_eval > score_t_data_integration_eval
# ruleorder: score_AESTETIK_eval > score_m_data_integration_eval
ruleorder: data_integrate_t_AESTETIK_eval > data_integrate_t_eval
ruleorder: data_integrate_m_AESTETIK_eval > data_integrate_m_eval

rule pmp_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        morphology_features_in = "results/{dataset}/preprocessing/merging/{image_feature_model}/morphology_features.npy"
    output:
        post_merge_processing_morphology_out = "results/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{image_feature_model}/pmp_m.npy" 
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log: 
        "logs/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{image_feature_model}/pmp.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/preprocessing/post_merge_processing.py \
            --adata_in {input.adata_in} \
            --morphology_features_in {input.morphology_features_in} \
            --samples {params.eval_samples} \
            --post_merge_processing_morphology_out {output.post_merge_processing_morphology_out} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

#=====================================================================#
#                      Data integration methods                       #
#=====================================================================#

# Batch-correcting transcriptomics rule for evaluation
# 1. Subset the AnnData object to tuning samples
# 2. Applying batch-integration method
rule data_integrate_t_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        param_file = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/best_params_t.yaml"
    output:
        data_integrated_t_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{hvg_num}/data_integrated_t.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{hvg_num}/data_integrate_t.log"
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
            --samples {params.eval_samples} \
            --method_tune {wildcards.method_tune} \
            --batch_key {wildcards.batch_key} \
            --hvg_num {wildcards.hvg_num} \
            > {log} 2>&1
        """

# Batch-correcting morphology rule for tuning
# 1. Subset the AnnData object to tuning samples
# 2. Applying batch-integration method on morphology embeddings
rule data_integrate_m_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        post_merge_processing_morphology_in = "results/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{image_feature_model}/pmp_m.npy",
        param_file = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/best_params_m.yaml"
    output:
        data_integrated_m_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/data_integrated_m.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/data_integrate_m.log"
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
            --samples {params.eval_samples} \
            --method_tune {wildcards.method_tune} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

# Clustering batch-corrected latent representation rule for evaluation
# 1. Subset the AnnData object to tuning samples
# 2. Applying bgm clustering with k-means++ initialization
rule cluster_data_integration_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        data_integrated_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/data_integrated_{modality}.npy"
    output:
        cluster_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/cluster_{modality}.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/cluster_{modality}.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/models/cluster.py \
            --adata_in {input.adata_in} \
            --latent_in {input.data_integrated_in} \
            --cluster_out {output.cluster_out} \
            --samples {params.eval_samples} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """


rule score_data_integration_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/cluster_{modality}.npy",
        latent_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/data_integrated_{modality}.npy"
    output:
        score_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/score_{modality}.csv"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/score_{modality}.log"
    conda:
        "evaluation-env"
    shell:
        """
        python -u workflow/scripts/evaluating/evaluate.py \
        --adata_in {input.adata_in} \
        --cluster_in {input.cluster_in} \
        --score_out {output.score_out} \
        --eval_samples {params.eval_samples} \
        --batch_key {wildcards.batch_key} \
        --latent_in {input.latent_in} \
        --dataset {wildcards.dataset} \
        > {log} 2>&1
        """    

#=====================================================================#
#                               AESTETIK                              #
#=====================================================================#
rule data_integrate_t_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        param_file = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/best_params_data_integration.yaml"
    output:
        data_integrated_t_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{hvg_num}/data_integrated_t.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{hvg_num}/data_integrate_t.log"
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
            --samples {params.eval_samples} \
            --method_tune {wildcards.method_tune} \
            --batch_key {wildcards.batch_key} \
            --hvg_num {wildcards.hvg_num} \
            > {log} 2>&1        
        """   

rule data_integrate_m_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        post_merge_processing_morphology_in = "results/{dataset}/eval/{fold_name}/batch_key_{batch_key}/{image_feature_model}/pmp_m.npy",
        param_file = "results/tuning/harmony/params/theta_2.yaml"
    output:
        data_integrated_m_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/data_integrated_m.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/data_integrate_m.log"
    conda:
        "integration-env"
    shell:
        """
        python -u workflow/scripts/models/AESTETIK/data_integrate_m.py \
            --adata_in {input.adata_in} \
            --post_merge_processing_morphology_in {input.post_merge_processing_morphology_in} \
            --param_file {input.param_file} \
            --data_integrated_m_out {output.data_integrated_m_out} \
            --samples {params.eval_samples} \
            --method_tune harmony \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1        
        """   

rule latent_cluster_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        batch_corrected_transcriptomics_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/{hvg_num}/data_integrated_t.npy",
        batch_corrected_morphology_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/data_integrated_m.npy",
        param_file_name_AESTETIK = "results/{dataset}/tune/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/AESTETIK/{model_tune}/best_params_AESTETIK.yaml"
    output:
        latent_out  = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/latent.npy",
        cluster_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/cluster.npy",
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1],
        loss_plot_filename = "{method_tune}-{model_tune}.png"
    conda:
        "aestetik-dev"
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/latent_cluster.log"
    shell:
        """
        python -u workflow/scripts/models/AESTETIK/run_AESTETIK.py \
            --adata_in {input.adata_in} \
            --batch_corrected_transcriptomics_in {input.batch_corrected_transcriptomics_in} \
            --batch_corrected_morphology_in {input.batch_corrected_morphology_in} \
            --latent_out {output.latent_out} \
            --cluster_out {output.cluster_out} \
            --param_file_name_AESTETIK {input.param_file_name_AESTETIK} \
            --samples {params.eval_samples} \
            --loss_plot_filename {params.loss_plot_filename} \
            --dataset {wildcards.dataset}
            > {log} 2>&1
        """

rule score_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/cluster.npy",
        latent_in = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/latent.npy"
    output:
        score_out = "results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/score.csv"    
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/{image_feature_model}/{hvg_num}/AESTETIK/{model_tune}/score.log"
    conda:
        "evaluation-env"
    shell:
        """
        python -u workflow/scripts/evaluating/evaluate.py \
        --adata_in {input.adata_in} \
        --cluster_in {input.cluster_in} \
        --latent_in {input.latent_in} \
        --eval_samples {params.eval_samples} \
        --score_out {output.score_out} \
        --batch_key {wildcards.batch_key} \
        --dataset {wildcards.dataset} \
        > {log} 2>&1
        """    