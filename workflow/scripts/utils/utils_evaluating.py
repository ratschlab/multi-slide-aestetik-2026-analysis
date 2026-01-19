import json
from typing import List, Optional

def generate_evaluation_file_paths_batch_integration_t(
    dataset: str,
    method_tune_list: List[str],
    fold_name_list: List[str],
    batch_key_list: List[str],
    ) -> List[str]:
    
    input_files = []

    for method_tune in method_tune_list:
        for fold_name in fold_name_list:
            for batch_key in batch_key_list:
                file_path_transcriptomics = f"results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/score_t.csv",
                input_files.append(file_path_transcriptomics)
    return input_files

def generate_evaluation_file_paths_batch_integration_m(
    dataset: str,
    method_tune_list: List[str],
    fold_name_list: List[str],
    batch_key_list: List[str]
    ) -> List[str]:
    
    input_files = []

    for method_tune in method_tune_list:
        for fold_name in fold_name_list:
            for batch_key in batch_key_list:
                file_path_transcriptomics = f"results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/score_m.csv",
                input_files.append(file_path_transcriptomics)
    return input_files

def generate_evaluation_file_paths_AESTETIK(
    dataset: str,
    method_tune_list: List[str],
    model_tune_list: List[str],
    fold_name_list: List[str],
    batch_key_list: List[str]
    ) -> List[str]:

    input_files = []

    for method_tune in method_tune_list:
        for model_tune in model_tune_list:
            for fold_name in fold_name_list:
                for batch_key in batch_key_list:
                    file_path = f"results/{dataset}/eval/{fold_name}/{method_tune}/batch_key_{batch_key}/AESTETIK/{model_tune}/score.csv"
                    input_files.append(file_path)
    return input_files

def generate_evaluation_file_paths_model(
    dataset: str,
    fold_name_list: List[str],
    model_name_list: str,
    batch_key_list: Optional[List[str]] = None
    ) -> List[str]:

    input_files = []

    for fold_name in fold_name_list:
        for model_name in model_name_list:
            if batch_key_list is None:
                file_path = f"results/{dataset}/eval/{fold_name}/{model_name}/score.csv"   
                input_files.append(file_path)
            else:
                for batch_key in batch_key_list:
                    file_path = f"results/{dataset}/eval/{fold_name}/{model_name}/batch_key_{batch_key}/score.csv" 
                    input_files.append(file_path)
    return input_files 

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