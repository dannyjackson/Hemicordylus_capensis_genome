#!/bin/bash
#SBATCH --job-name=yahs
#SBATCH --array=1-2
#SBATCH --cpus-per-task=4
#SBATCH --mem=64g
#SBATCH --time=8:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --output=%x_%A_%a.out

# Scaffold each haplotype with YaHS. Array task 1 = hap1, 2 = hap2.
# Usage: sbatch 3c_yahs.sh WORK      (WORK = the hic_mapping folder)

source myconda
mamba activate hic_env
set -eo pipefail

WORK=$1
hap=hap${SLURM_ARRAY_TASK_ID}

mkdir -p ${WORK}/yahs && cd ${WORK}/yahs

yahs -q 10 -o ${hap} --no-contig-ec \
    ${WORK}/bwa-mem3/index/${hap}.fa \
    ${WORK}/bwa-mem3/${hap}.bwa-mem3.hic.bam
