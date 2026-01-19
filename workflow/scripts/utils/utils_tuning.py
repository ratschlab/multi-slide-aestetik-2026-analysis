import os
import yaml
from itertools import product
from typing import List

def split_samples(
    samples: str
    ) -> List[str]:
    """
    Split an underscore-separated sample string into a list of sample names.
    """
    return samples.split("_")

def subset_by_samples(adata, sample_list: List[str]):
    mask = adata.obs["sample"].isin(sample_list)
    adata_subset = adata[mask].copy()
    
    adata_subset.X = adata_subset.layers["counts"].copy()
    adata_subset.layers["counts"] = adata_subset.X

    return adata_subset


def construct_sample_name(samples: List[str]) -> str:
    """
    Construct a unique name by joining sorted sample names with underscores.
    """
    return "_".join(sorted(samples))

def construct_param_file_name(setting: dict) -> str:
    """
    Generate a filename from a parameter dictionary.
    Example: {'window_size': 5, 'learning_rate': 0.01} -> 'learning_rate_0.01_window_size_5'
    """
    return "_".join(f"{key}_{value}" for key, value in sorted(setting.items()))

def generate_parameter_combinations(param_dict: dict) -> List[dict]:
    """
    Generate all possible combinations of parameters as a list of dictionaries.
    """
    if not param_dict:
        return [{}]
    keys = list(param_dict.keys())
    values_product = product(*param_dict.values())
    return [dict(zip(keys, values)) for values in values_product]

def prepare_tuning_configs(DATASET: str):
    def load_yaml(file_path):
        with open(file_path, 'r') as stream:
            return yaml.safe_load(stream)

    def write_yaml(file_path, content):
        os.makedirs(os.path.dirname(file_path), exist_ok=True)
        if not os.path.isfile(file_path):
            with open(file_path, 'w') as outfile:
                yaml.dump(content, outfile, default_flow_style=False)

    def generate_param_files(method_model_name, config_path_template, output_dir_template):
        param_info = load_yaml(config_path_template.format(method_model_name))
        parameter_settings = generate_parameter_combinations(param_info)
        param_file_names = []

        for setting in parameter_settings:
            file_name = f"{construct_param_file_name(setting)}.yaml"
            file_path = output_dir_template.format(method_model_name) + file_name
            write_yaml(file_path, setting)
            param_file_names.append(file_name.replace(".yaml", ""))

        return param_file_names

    with open(f"config/data/{DATASET}/info_ablation.yaml", 'r') as stream:
        DATASET_INFO_ABLATION = yaml.safe_load(stream)

    with open(f"config/data/{DATASET}/info.yaml", 'r') as stream:
        DATASET_INFO = yaml.safe_load(stream)

    CROSS_VALIDATION_SPLIT_DW = DATASET_INFO_ABLATION.get("CROSS_VALIDATION_SPLIT_DONORWISE", dict())
    CROSS_VALIDATION_SPLIT_CD = DATASET_INFO_ABLATION.get("CROSS_VALIDATION_SPLIT_CROSSDONOR", dict())

    MODEL_TUNE_ABLATION = DATASET_INFO_ABLATION.get("MODEL_TUNE", list())
    METHOD_TUNE_ABLATION = DATASET_INFO_ABLATION.get("METHOD_TUNE", list())

    MODEL_TUNE = DATASET_INFO.get("MODEL_TUNE", list())

    SPLIT_NAMES_DONORWISE = []
    FOLD_NAMES_DONORWISE = []
    SPLIT_NAMES_CROSSDONOR = []
    FOLD_NAMES_CROSSDONOR = []

    SPLIT_DICT = {}

    PARAM_FILE_NAMES_ABLATION_DICT = {}
    PARAM_FILE_NAMES_DICT = {}

    # donor-wise cross-validation
    if CROSS_VALIDATION_SPLIT_DW:
        for fold_name_donorwise in CROSS_VALIDATION_SPLIT_DW.keys():
            train_on, test_on = CROSS_VALIDATION_SPLIT_DW[fold_name_donorwise]
            train_str = construct_sample_name(train_on)
            test_str = construct_sample_name(test_on)
            split_name = f"{train_str}_test_{test_str}"

            SPLIT_DICT[train_str] = test_on
            SPLIT_DICT[test_str] = train_on
            SPLIT_DICT[split_name] = fold_name_donorwise
            SPLIT_DICT[fold_name_donorwise] = [train_on, test_on]


            SPLIT_NAMES_DONORWISE.append(split_name)
            FOLD_NAMES_DONORWISE.append(fold_name_donorwise)

    # cross-donor cross-validation
    if CROSS_VALIDATION_SPLIT_CD:
        for fold_name_agg in CROSS_VALIDATION_SPLIT_CD.keys():
            train_on, test_on = CROSS_VALIDATION_SPLIT_CD[fold_name_agg]
            train_str = construct_sample_name(train_on)
            test_str = construct_sample_name(test_on)
            split_name = f"{train_str}_test_{test_str}"

            SPLIT_DICT[train_str] = test_on
            SPLIT_DICT[test_str] = train_on
            SPLIT_DICT[split_name] = fold_name_agg
            SPLIT_DICT[fold_name_agg] = [train_on, test_on]

            SPLIT_NAMES_CROSSDONOR.append(split_name)
            FOLD_NAMES_CROSSDONOR.append(fold_name_agg)

    for method_tune_ablation in METHOD_TUNE_ABLATION:
        method_conf = f"config/integration/config_{method_tune_ablation}.yaml"
        output_dir = f"results/tuning/{method_tune_ablation}/params/"
        PARAM_FILE_NAMES_ABLATION_DICT[method_tune_ablation] = generate_param_files(method_tune_ablation, method_conf, output_dir)

    for model_tune_ablation in MODEL_TUNE_ABLATION:
        model_conf = f"config/model/config_{model_tune_ablation}.yaml"
        output_dir = "results/tuning/AESTETIK/params/"
        PARAM_FILE_NAMES_ABLATION_DICT[model_tune_ablation] = generate_param_files(model_tune_ablation, model_conf, output_dir)

    for model_tune in MODEL_TUNE:
        model_conf = f"config/model/config_{model_tune}.yaml"
        output_dir = f"results/tuning/{model_tune}/params/"
        PARAM_FILE_NAMES_DICT[model_tune] = generate_param_files(model_tune, model_conf, output_dir)
    return (
        SPLIT_NAMES_DONORWISE, SPLIT_NAMES_CROSSDONOR, 
        FOLD_NAMES_DONORWISE, FOLD_NAMES_CROSSDONOR,
        SPLIT_DICT,
        PARAM_FILE_NAMES_ABLATION_DICT, PARAM_FILE_NAMES_DICT
        )
