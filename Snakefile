#######################################
#            Configuration            #
#######################################
configfile: "config.yaml"

#######################################
#              Targets                #
#######################################
localrules: all

rule all:
    input:
        "results/seurat_scATOMIC.rds",
        "results/scATOMIC_cell_results.parquet",
        "results/scATOMIC_umap.png",

#######################################
#         Cell type annotation        #
#######################################
rule run_scATOMIC:
    """Annotate selected cells and export the SeuratObj, report & UMAP"""
    input:
        rds="data/external_breast/seurat.rds",
    output:
        rds="results/seurat_scATOMIC.rds",
        report="results/scATOMIC_cell_results.parquet",
        umap="results/scATOMIC_umap.png",
    params:
        seed=config["scATOMIC"]["seed"],
        use_cnvs=config["scATOMIC"]["use_cnvs"],
        sample_column=config["scATOMIC"]["sample_column"],
        known_cancer_type=config["scATOMIC"].get("known_cancer_type"),
        samples=config["scATOMIC"].get("samples", "all"),
        analysis_mode=config["scATOMIC"].get("analysis_mode", "per_sample"),
    threads:
        config["scATOMIC"]["cores"]
    log:
        "logs/scATOMIC.log",
    script:
        "scripts/analysis.R"
