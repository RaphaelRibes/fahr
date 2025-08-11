# Snakefile
# Pipeline pour le filtrage de VCF et l'analyse d'hétérozygotie avec RHetA.

import os
from snakemake.io import expand

# --- 1. Configuration et Découverte des Fichiers ---

configfile: ".config/master-config.yaml"

BASE_DIR = config["base_dir"]
OUTPUT_DIR = "results"
comparaisonS = config["comparaisons"]

def find_common_pops(base_path, comparaison_dirs):
    if not comparaison_dirs:
        return []
    try:
        common_set = set(os.listdir(os.path.join(base_path, comparaison_dirs[0])))
    except FileNotFoundError:
        raise FileNotFoundError(f"Le répertoire de comparaison '{comparaison_dirs[0]}' n'existe pas dans '{base_path}'")
    for comp_dir in comparaison_dirs[1:]:
        try:
            current_set = set(os.listdir(os.path.join(base_path, comp_dir)))
            common_set.intersection_update(current_set)
        except FileNotFoundError:
             print(f"Avertissement : Le répertoire de comparaison '{comp_dir}' n'a pas été trouvé. Il sera ignoré.")
    print(f"Populations communes trouvées : {list(common_set)}")
    return list(common_set)

# Renommage de COMMON_POPS en COMMON_POPULATIONS pour la clarté
COMMON_POPULATIONS = find_common_pops(BASE_DIR, comparaisonS)

if not COMMON_POPULATIONS:
    raise SystemExit("Erreur : Aucune population commune n'a été trouvée. Vérifiez vos répertoires d'entrée.")


# --- 2. Définition des Règles du Pipeline ---

rule all:
    input:
        os.path.join(OUTPUT_DIR, "boxplot.png")
    message: "Pipeline terminé. Le rapport final est disponible dans {input}."


rule filter_vcf:
    input:
        vcf=os.path.join(BASE_DIR, "{comparaison}", "{population}", "GLNEXUS", "joint_calls.vcf.gz")
    output:
        filtered_vcf=os.path.join(OUTPUT_DIR, "filtered", "{population}_{comparaison}_filtered.vcf.gz")
    params:
        dp_min=config["dp_min"],
        dp_max=config["dp_max"],
        qual=lambda wildcards, input: config["qual_long_read"] if "long_read" in str(input.vcf) else config["qual_default"],
        filtered_dir=os.path.join(OUTPUT_DIR, "filtered")
    threads: 2
    resources:
        mem_mb=10000
    log:
        os.path.join(OUTPUT_DIR, "logs", "filter_vcf", "{comparaison}_{population}.log")
    shell:
        """
        mkdir -p $(dirname {output.filtered_vcf})

        ./scripts/filter.sh \
        {input.vcf} \
        {params.filtered_dir} \
        {params.dp_min} \
        {params.dp_max} \
        {params.qual} \
        """

rule run_rheta:
    input:
        vcf=os.path.join(OUTPUT_DIR, "filtered", "{population}_{comparaison}_filtered.vcf.gz")
    output:
        counted_file=os.path.join(OUTPUT_DIR, "counted", "{comparaison}_{population}_results.tsv")
    params:
        rheta_tool=config["rheta_executable"]
    log:
        os.path.join(OUTPUT_DIR, "logs", "run_rheta", "{comparaison}_{population}.log")
    shell:
        """
        {params.rheta_tool} --input {input.vcf} --output {output.counted_file} > {log} 2>&1
        """

rule plot_results:
    input:
        result_files=expand(os.path.join(OUTPUT_DIR, "counted", "{comparaison}_{population}_results.tsv"),
                            comparaison=comparaisonS,
                            population=COMMON_POPULATIONS)
    output:
        report=os.path.join(OUTPUT_DIR, "boxplot.png")
    log:
        os.path.join(OUTPUT_DIR, "logs", "plot_results.log")
    script:
        "scripts/plotit.py"
