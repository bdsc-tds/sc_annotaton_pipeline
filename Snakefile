configfile: "config.yaml"

#######################################
#         scATOMIC annotation         #
#######################################
rule run_scATOMIC:
    input:
        rds="data/external_breast/seurat.rds",
    output:
        rds="results/scATOMIC/seurat_scATOMIC.rds",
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
        # Or: data=["data/counts.h5", "data/metadata.parquet"],
        data=["data/external_breast/seurat.rds"],
        script="scripts/PANGEA/script.py",
    output:
        rds="results/PANGEA/seurat_PANGEA.rds",
        report="results/PANGEA/PANGEA_cell_results.parquet",
        umap="results/PANGEA/PANGEA_umap.png",
        counts="results/PANGEA/pyObj/counts_pangea.h5",
        metadata="results/PANGEA/pyObj/metadata_PANGEA.parquet",
    params:
        seed=config["PANGEA"]["seed"],
        target_level=config["PANGEA"]["target_level"],
        majority_voting="true" if config["PANGEA"]["majority_voting"] else "false",
        use_gpu="true" if config["PANGEA"].get("use_gpu", False) else "false",
    threads: config["PANGEA"]["cores"]
    shell:
        ".venv-pangea/bin/python -u {input.script:q} "
        "--inputs {input.data:q} --outputs {output:q} --threads {threads} "
        "--seed {params.seed} --target-level {params.target_level} "
        "--majority-voting {params.majority_voting} --use-gpu {params.use_gpu}"
