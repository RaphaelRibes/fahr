#!/bin/bash
#SBATCH --mem=10G
#SBATCH --cpus-per-task=2

mkdir -p "${2}"

basefile=$(basename ${1%.vcf.gz})
basefolder=$(echo "$1" | cut -d'/' -f 11)
comparaison=$(echo "$1" | cut -d'/' -f 10)
echo "Processing pop: $basefolder"

DP_MAX=${3}
DP_MIN=${4}

QUAL=${5}
# if the end of the file is long_read, then the depth filter is set to 20, otherwise it is set to 10
if [[ "$basefile" == *long_read* ]]; then
  QUAL=0
fi

pixi run bcftools filter --threads 2 -Oz -o "${2}/${basefolder}_${comparaison}_depth_filtered.vcf.gz" -S . -e "FORMAT/DP<${DP_MAX} & FORMAT/DP>${DP_MIN}" "$1"
pixi run bcftools view --threads 2 -m2 -M2 --types snps -i "QUAL>=${QUAL}" "${2}/${basefolder}_${comparaison}_depth_filtered.vcf.gz" -Oz -o "${2}/${basefolder}_${comparaison}_filtered.vcf.gz"
rm "${2}/${basefolder}_${comparaison}_depth_filtered.vcf.gz"