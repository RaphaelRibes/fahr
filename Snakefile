# Snakefile
# Pipeline pour le filtrage de VCF et l'analyse d'hétérozygotie avec RHetA.
# Version 2: Adapté pour un RHetA parallélisé (un fichier en entrée).

import os
from snakemake.io import expand

# --- 1. Configuration et Découverte des Fichiers ---

configfile: ".config/master-config.yaml"

BASE_DIR = config["base_dir"]
OUTPUT_DIR = config["output_dir"]
COMPARISONS = config["comparisons"]

def find_common_pops(base_path, comparison_dirs):
    if not comparison_dirs:
        return []
    try:
        common_set = set(os.listdir(os.path.join(base_path, comparison_dirs[0])))
    except FileNotFoundError:
        raise FileNotFoundError(f"Le répertoire de comparaison '{comparison_dirs[0]}' n'existe pas dans '{base_path}'")
    for comp_dir in comparison_dirs[1:]:
        try:
            current_set = set(os.listdir(os.path.join(base_path, comp_dir)))
            common_set.intersection_update(current_set)
        except FileNotFoundError:
             print(f"Avertissement : Le répertoire de comparaison '{comp_dir}' n'a pas été trouvé. Il sera ignoré.")
    print(f"Populations communes trouvées : {list(common_set)}")
    return list(common_set)

COMMON_POPS = find_common_pops(BASE_DIR, COMPARISONS)

if not COMMON_POPS:
    raise SystemExit("Erreur : Aucune population commune n'a été trouvée. Vérifiez vos répertoires d'entrée.")


# --- 2. Définition des Règles du Pipeline ---

rule all:
    input:
        os.path.join(OUTPUT_DIR, "plots", "results.html")
    message: "Pipeline terminé. Le rapport final est disponible dans {input}."


rule filter_vcf:
    input:
        vcf=os.path.join(BASE_DIR, "{comparison}", "{pop}", "GLNEXUS", "joint_calls.vcf.gz")
    output:
        filtered_vcf=os.path.join(OUTPUT_DIR, "pop_filtered", "{pop}_{comparison}_filtered.vcf.gz")
    params:
        dp_min=config["dp_min"],
        dp_max=config["dp_max"],
        qual=lambda wildcards, input: config["qual_long_read"] if "long_read" in str(input.vcf) else config["qual_default"]
    threads: 2
    resources:
        mem_mb=10000
    log:
        os.path.join(OUTPUT_DIR, "logs", "filter_vcf", "{pop}_{comparison}.log")
    shell:
        """
        tmp_depth_filtered=$(mktemp --suffix=.vcf.gz)
        pixi run bcftools filter --threads {threads} -Oz -o $tmp_depth_filtered \
            -e 'FORMAT/DP < {params.dp_min} | FORMAT/DP > {params.dp_max}' {input.vcf} > {log} 2>&1
        pixi run bcftools view --threads {threads} -m2 -M2 --types snps \
            -i 'QUAL >= {params.qual}' $tmp_depth_filtered \
            -Oz -o {output.filtered_vcf} >> {log} 2>&1
        rm $tmp_depth_filtered
        """

# Règle "run_rheta" (MODIFIÉE) : S'exécute pour chaque fichier VCF.
rule run_rheta:
    input:
        vcf=os.path.join(OUTPUT_DIR, "pop_filtered", "{pop}_{comparison}_filtered.vcf.gz")
    output:
        # La sortie est maintenant un fichier de résultat spécifique (ex: .csv).
        counted_file=os.path.join(OUTPUT_DIR, "counted", "{pop}_{comparison}_results.csv")
    params:
        rheta_tool=config["rheta_executable"]
    log:
        os.path.join(OUTPUT_DIR, "logs", "run_rheta", "{pop}_{comparison}.log")
    shell:
        """
        # Exécute RHetA sur un seul fichier d'entrée.
        # Assurez-vous que les arguments --input et --output correspondent à votre outil.
        {params.rheta_tool} --input {input.vcf} --output {output.counted_file} > {log} 2>&1
        """

# Règle "plot_results" (MODIFIÉE) : Agrège tous les résultats individuels.
rule plot_results:
    input:
        # Dépend de la liste de TOUS les fichiers de résultats générés par RHetA.
        result_files=expand(os.path.join(OUTPUT_DIR, "counted", "{pop}_{comparison}_results.csv"),
                            pop=COMMON_POPS,
                            comparison=COMPARISONS)
    output:
        report=os.path.join(OUTPUT_DIR, "plots", "results.html")
    log:
        os.path.join(OUTPUT_DIR, "logs", "plot_results.log")
    script:
        "scripts/plotit.py"
