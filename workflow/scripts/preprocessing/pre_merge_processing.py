import anndata 
import argparse
import yaml
import numpy as np

def parse_args(): 
    parser = argparse.ArgumentParser() 

    parser.add_argument(
        "--adata_in", 
        required=True
    )
    parser.add_argument(
        "--adata_out", 
        required=True
    )
    parser.add_argument(
        "--sample_meta_path", 
        required=True
    )
    parser.add_argument(
        "--morphology_features_path",
        required=True
    )
    return parser.parse_args()


def pre_merge_processing(
    adata: anndata.AnnData,
    sample_meta_path: str
):
    print("[DEBUG]: Loading sample config YAML file ...")
    with open(sample_meta_path, "r") as f:
        SAMPLE_INFO = yaml.safe_load(f)

    if "SAMPLE" in SAMPLE_INFO:
        adata.obs["sample"] = SAMPLE_INFO["SAMPLE"]
        print(f"[DEBUG]: sample = {SAMPLE_INFO['SAMPLE']}")

    if "DONOR" in SAMPLE_INFO:
        adata.obs["donor"] = SAMPLE_INFO["DONOR"]
        print(f"[DEBUG]: donor = {SAMPLE_INFO['DONOR']}")

    if "SLIDE" in SAMPLE_INFO:
        adata.obs["slide"] = str(SAMPLE_INFO["SLIDE"]) + "_" + str(SAMPLE_INFO["DONOR"]) 
        print(f"[DEBUG]: slide = {SAMPLE_INFO['SLIDE']}")

    if "REPLICATE" in SAMPLE_INFO:
        adata.obs["replicate"] = SAMPLE_INFO["REPLICATE"]
        print(f"[DEBUG]: replicate = {SAMPLE_INFO['REPLICATE']}")


    return adata


def main():
    args = parse_args()
    
    adata = anndata.read_h5ad(args.adata_in)

    print("[DEBUG] Add morphology features to adata")
    morphology_features_path = args.morphology_features_path 
    morphology_features = np.load(morphology_features_path)
    adata.obsm["morphology_features"] = morphology_features

    print("[DEBUG] Add meta information to adata")
    adata_processed = pre_merge_processing(
        adata=adata,
        sample_meta_path=args.sample_meta_path
    )
    adata_processed.write_h5ad(args.adata_out)

if __name__ == "__main__":
    main()