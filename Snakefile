configfile: "config.yaml"

from pathlib import Path

DATA_DIR = Path("data/lung_breast")


def available_data(kind):
    inputs = {
        "data_rds": [str(DATA_DIR / "seurat.rds")],
        "data_py": [str(DATA_DIR / "counts.h5"), str(DATA_DIR / "metadata.parquet")],
    }
    inputs = {key: paths if all(Path(p).is_file() for p in paths) else []
              for key, paths in inputs.items()}
    return inputs[kind]

#######################################
#         scATOMIC annotation         #
#######################################
rule run_scATOMIC:
    input:
        data_rds=lambda _: available_data("data_rds"),
        data_py=lambda _: available_data("data_py"),
    output:
        rds="results/scATOMIC/outputObjs/seurat_scATOMIC.rds",
        report="results/scATOMIC/scATOMIC_cell_results.parquet",
        umap="results/scATOMIC/scATOMIC_umap.png",
    params:
        seed=config["scATOMIC"]["seed"],
        use_cnvs=config["scATOMIC"]["use_cnvs"],
        known_cancer_type=config["scATOMIC"].get("known_cancer_type"),
        analysis_mode=config["scATOMIC"]["analysis_mode"],
        sample_column=config["scATOMIC"]["sample_column"],
        samples=config["scATOMIC"]["samples"],
    threads: config["scATOMIC"]["cores"]
    script:
        "scripts/scATOMIC/scATOMIC.R"

#######################################
#          PANGEA annotation          #
#######################################
rule run_PANGEA:
    input:
        data_rds=lambda _: available_data("data_rds"),
        data_py=lambda _: available_data("data_py"),
        script="scripts/PANGEA/script.py",
    output:
        rds="results/PANGEA/outputObjs/seurat_PANGEA.rds",
        report="results/PANGEA/PANGEA_cell_results.parquet",
        umap="results/PANGEA/PANGEA_umap.png",
        counts="results/PANGEA/outputObjs/counts_pangea.h5",
        metadata="results/PANGEA/outputObjs/metadata_PANGEA.parquet",
    params:
        seed=config["PANGEA"]["seed"],
        target_level=config["PANGEA"]["target_level"],
        majority_voting="true" if config["PANGEA"]["majority_voting"] else "false",
        use_gpu="true" if config["PANGEA"].get("use_gpu", False) else "false",
    threads: config["PANGEA"]["cores"]
    shell:
        ".venv-pangea/bin/python -u {input.script:q} "
        "--inputs {input.data_rds:q} {input.data_py:q} --outputs {output:q} --threads {threads} "
        "--seed {params.seed} --target-level {params.target_level} "
        "--majority-voting {params.majority_voting} --use-gpu {params.use_gpu}"

#######################################
#       All annotations       #
#######################################
rule combine_results:
    input:
        atomic_rds=rules.run_scATOMIC.output.rds,
        atomic_report=rules.run_scATOMIC.output.report,
        pangea_rds=rules.run_PANGEA.output.rds,
        pangea_report=rules.run_PANGEA.output.report,
        counts=rules.run_PANGEA.output.counts,
    output:
        rds="results/all/outputObJ/seurat_all.rds",
        counts="results/all/outputObJ/counts_all.h5",
        metadata="results/all/outputObJ/metadata_all.parquet",
        report="results/all/cell_results/all_cell_results.parquet",
        atomic_report="results/all/cell_results/scATOMIC_cell_results.parquet",
        pangea_report="results/all/cell_results/PANGEA_cell_results.parquet",
        atomic_umap="results/all/umaps/scATOMIC_umap.png",
        pangea_l1_umap="results/all/umaps/PANGEA_L1_umap.png",
        pangea_l2_umap="results/all/umaps/PANGEA_L2_umap.png",
    params:
        include_pangea_details=config.get("combined", {}).get("include_pangea_details", False),
        include_scatomic_details=config.get("combined", {}).get("include_scatomic_details", False),
    threads: 1
    script:
        "scripts/all/all.R"

#######################################
#          Full annotation workflow   #
#######################################
rule run_all:
    input:
        rules.run_scATOMIC.output,
        rules.run_PANGEA.output,
        rules.combine_results.output,
