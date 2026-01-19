# Towards Cross-Sample Alignment for Multi-Modal Representation Learning in Spatial Transcriptomics
This repository contains the code to reproduce the results of the paper "Towards Cross-Sample Alignment for Multi-Modal Representation Learning in Spatial Transcriptomics". We share the Snakemake 
pipeline used for the analysis.

## Snakemake overview
This section outlines the organization of the repository for this Snakemake pipeline.
- `config/`: [data-specific](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/config/data), [batch-correction](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/config/integration), and [model](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/config/model) configuration files
- `envs/`: Conda environment YAML files for reproducible software environments
- `plotting_notebooks/`: [notebooks](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/plotting_notebooks) for plotting the figures in the paper
- `workflow/`: analysis workflow components
  - `notebooks/`: [Jupyter notebooks](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/notebooks) for aggregating the evaluation scores across folds used for plotting
  - `rules/`: Snakemake rules organized by task ([preprocessing](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/rules/preprocessing), [tuning](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/rules/tuning), [evaluating](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/rules/evaluating))
  - `scripts/`: Python scripts for [preprocessing](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/scripts/preprocessing), [model workflow](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/scripts/models), [parameter tuning](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/scripts/tuning), and [evaluation](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/workflow/scripts/evaluating)
  - `Snakefile.<method>.<dataset>`: Snakefile for running `<method>` on dataset `<dataset>`

## Getting started
### 1. Installing conda environments
The conda environments required for the different rules and the plotting notebooks are provided as YAML files [here](https://github.com/ratschlab/projects2025-bsc-thesis-multi-slide-st-rep/tree/main/envs). They can be created by running:
```bash
conda env create -f=path/to/environment.yaml
```
### 2. Data structuring
The datasets can be found downloaded from:
- LIBD Human DLPFC dataset: [https://github.com/LieberInstitute/HumanPilot]() and [http://research.libd.org/spatialLIBD]()
- Tumor Profiler dataset: [https://github.com/ratschlab/st-rep ]()
- USZ Lung Cancer dataset: [https://zenodo.org/records/14620362]()

The repository includes a pre-defined folder hierarchy within the `data/` directory. The downloaded samples need to be placed into their respective folders. Below is an example for a single sample of the LIBD Human DLPFC dataset:

```text
data/dataset/maynard_human_brain_analysis/
├── h5ad/
│   └── 151507.h5ad
├── image/
│   └── 151507.tif
└── meta/
    └── 151507.json
```

### 2. Config files
The execution profile for Snakemake, which contains the resource allocations (CPU, GPU, Memory), is located [here](https://github.com/ratschlab/multi-slide-aestetik-2026-analysis/tree/master/config/slurm).

Each dataset subdirectory in `config/data/` contains an `info.yaml` file. It defines dataset-specific metadata and the nested cross-validation folds used for tuning and testing.
### 3. Running the pipeline
The pipeline is executed incrementally. The command must be run multiple times, with the target outputs in the Snakefile being uncommented step-by-step.
#### Execution steps:
1. Open the specific `Snakefile.<method>.<dataset>` you wish to run.
2. Locate `rule all` at the bottom of the file.
3. Uncomment the `expand()` function for the current step (e.g., start with Step 1).
4. Execute the command template below.
5. Repeat for subsequent steps (e.g., Step 2) once the previous run completes successfully.

#### Command template
```bash
  snakemake --profile slurm --use-conda --rerun-incomplete --snakefile workflow/Snakefile.<method>.<dataset>
```
#### Available methods
- `AESTETIK`
- `CancerFoundation`
#### Available datasets 
- `maynard` (LIBD Human DLPFC dataset)
- `10x_TuPro` (Tumor Profiler dataset)
- `TLS` (USZ Lung Cancer dataset)
  
The placeholders `<method>` and `<dataset>` in the command template need to be replaced with one of the options above. The command is run from the root directory of the project. This pipeline was developed using Snakemake version 9.5.1. 

### 4. Visualizing the workflow
To better understand the logical flow and rule dependencies of the pipeline, Snakemake can create a dependency graph of the rules, which can be piped into an image file:
```bash
snakemake -s Snakefile.<model>.<dataset> --rulegraph | dot -Tpng > rulegraph.png
```
The example below shows the workflow for `batch-correction + AESTETIK` after data merging on the LIBD Human DLPFC dataset:

![rule_graph_tuning_evaluation](rulegraph_tuning_evaluation_single_donor.png)
