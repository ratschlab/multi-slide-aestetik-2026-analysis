ruleorder: latent_cluster_CancerFoundation_Harmony_AESTETIK_eval > latent_CancerFoundation_Harmony_eval
ruleorder: latent_cluster_CancerFoundation_Harmony_AESTETIK_eval > cluster_CancerFoundation_Harmony_eval
ruleorder: score_CancerFoundation_Harmony_AESTETIK_eval > score_CancerFoundation_Harmony_eval

rule latent_CancerFoundation_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        model_dir = "data/models/CancerFoundation/assets"
    output:
        latent_out = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/latent.npy",
        embedding_out = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/embedding.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/latent.log"
    conda:
        "cancerfoundation"
    shell:
        """
        export PYTHONPATH=/cluster/work/grlab/projects/projects2025-bsc-thesis-multi-slide-st-rep/CancerFoundation:/cluster/work/grlab/projects/projects2025-bsc-thesis-multi-slide-st-rep/projects/04_data_integration_benchmarking/projects2025-bsc-thesis-multi-slide-st-rep/workflow/scripts
        python -u workflow/scripts/models/CancerFoundation/run_CancerFoundation.py \
            --adata_in {input.adata_in} \
            --samples {params.eval_samples} \
            --model_dir {input.model_dir} \
            --latent_out {output.latent_out} \
            --embedding_out {output.embedding_out} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

rule cluster_CancerFoundation_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        latent_in = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/latent.npy"
    output:
        cluster_out = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/cluster.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/cluster.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/models/cluster.py \
            --adata_in {input.adata_in} \
            --latent_in {input.latent_in} \
            --cluster_out {output.cluster_out} \
            --samples {params.eval_samples} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """

rule score_CancerFoundation_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_in = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/cluster.npy",
        latent_in = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/latent.npy"
    output:
        score_out = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/score.csv"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1] 
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/score.log"       
    conda:
        "evaluation-env"
    shell:
        """
        python -u workflow/scripts/evaluating/evaluate.py \
            --adata_in {input.adata_in} \
            --cluster_in {input.cluster_in} \
            --latent_in {input.latent_in} \
            --score_out {output.score_out} \
            --eval_samples {params.eval_samples} \
            --batch_key {wildcards.batch_key} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """

rule latent_CancerFoundation_Harmony_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        latent_uncorrected_in = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/latent.npy",
        param_file = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/best_params.yaml"
    output:
        latent_corrected_out = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1] 
    log: 
        "logs/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent.log"
    conda:
        "integration-env"
    shell:
        """
        python -u workflow/scripts/models/CancerFoundation/batch_correct_harmony.py \
            --adata_in {input.adata_in} \
            --param_file {input.param_file} \
            --latent_uncorrected_in {input.latent_uncorrected_in} \
            --latent_corrected_out {output.latent_corrected_out} \
            --samples {params.eval_samples} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """

rule cluster_CancerFoundation_Harmony_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        latent_corrected_in = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent.npy"
    output: 
        cluster_out = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/cluster.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1] 
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/cluster.log"
    conda:
        "aestetik-dev"
    shell:
        """
        python -u workflow/scripts/models/cluster.py \
            --adata_in {input.adata_in} \
            --latent_in {input.latent_corrected_in} \
            --cluster_out {output.cluster_out} \
            --samples {params.eval_samples} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1        
        """ 

rule score_CancerFoundation_Harmony_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_corrected_in =  "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/cluster.npy",
        latent_corrected_in = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/latent.npy"
    output:
        score_out = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/score.csv"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1] 
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/score.log"       
    conda:
        "evaluation-env"
    shell:
        """
        python -u workflow/scripts/evaluating/evaluate.py \
            --adata_in {input.adata_in} \
            --cluster_in {input.cluster_corrected_in} \
            --latent_in {input.latent_corrected_in} \
            --score_out {output.score_out} \
            --eval_samples {params.eval_samples} \
            --batch_key {wildcards.batch_key} \
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """

#=====================================================================#
#                               AESTETIK                              #
#=====================================================================#

rule data_integrate_t_CancerFoundation_Harmony_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        latent_uncorrected_in = "results/{dataset}/eval/{fold_name}/CancerFoundation/batch_key_{batch_key}/latent.npy",
        param_file = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/best_params_data_integration.yaml"
    output:
        latent_corrected_out = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/latent_corrected.npy"
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/latent_corrected.log"
    conda:
        "integration-env"
    shell:
        """
        python -u workflow/scripts/models/CancerFoundation/batch_correct_harmony.py \
            --adata_in {input.adata_in} \
            --param_file {input.param_file} \
            --latent_uncorrected_in {input.latent_uncorrected_in} \
            --latent_corrected_out {output.latent_corrected_out} \
            --samples {params.eval_samples} \
            --batch_key {wildcards.batch_key} \
            > {log} 2>&1
        """ 

rule latent_cluster_CancerFoundation_Harmony_AESTETIK_eval:
    input: 
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        batch_corrected_morphology_in = "results/{dataset}/eval/{fold_name}/harmony/batch_key_{batch_key}/inception/AESTETIK/{model_tune}/data_integrated_m.npy",
        batch_corrected_transcriptomics_in = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/latent_corrected.npy",
        param_file_name_AESTETIK = "results/{dataset}/tune/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/best_params_AESTETIK.yaml"
    output:
        latent_out  = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/latent.npy",
        cluster_out = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/cluster.npy",
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1],
        loss_plot_filename = "CancerFoundation_Harmony-{model_tune}.png"
    conda:
        "aestetik-dev"
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/latent_cluster.log"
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
            --dataset {wildcards.dataset} \
            > {log} 2>&1
        """

rule score_CancerFoundation_Harmony_AESTETIK_eval:
    input:
        adata_in = "results/{dataset}/preprocessing/merging/merged.h5ad",
        cluster_in = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/cluster.npy",
        latent_in = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/latent.npy"
    output:
        score_out = "results/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/score.csv"    
    params:
        eval_samples = lambda wildcards: CROSS_VALIDATION_SPLIT_DICT[wildcards.fold_name][1]
    log:
        "logs/{dataset}/eval/{fold_name}/CancerFoundation_Harmony/batch_key_{batch_key}/AESTETIK/{model_tune}/score.log"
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