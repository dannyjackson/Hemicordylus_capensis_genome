#!/bin/bash
#SBATCH --job-name=pretext_map
#SBATCH --cpus-per-task=4
#SBATCH --mem=24g
#SBATCH --time=12:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --output=%x_%j.out

if [ $# -lt 2 ]; then
    echo "Makes Pretext contact maps from one Hi-C BAM written by 3a_map_hic.sh."
    echo ""
    echo "Usage: sbatch 4a_pretext_map.sh BAM OUTPUT_DIR"
    echo "  BAM         a <name>.<aligner>.hic.bam file"
    echo "  OUTPUT_DIR  where the .pretext files are written"
    echo ""
    echo "Output: two maps, one keeping all reads (MAPQ >= 0) and one with MAPQ >= 10:"
    echo "  OUTPUT_DIR/<name>.<aligner>.mapq0.pretext"
    echo "  OUTPUT_DIR/<name>.<aligner>.mapq10.pretext"
    exit 1
fi

source myconda
mamba activate hic_env

BAM=$1
OUT=$2
NAME=$(basename ${BAM} .hic.bam)
mkdir -p ${OUT}

# PretextMap reads SAM from stdin (-h keeps the header with scaffold names and lengths).
# Scaffolds are ordered longest first. --mapq is always set because its default
# differs between PretextMap versions.
for mapq in 0 10; do
    samtools view -h -@ 3 ${BAM} \
        | PretextMap -o ${OUT}/${NAME}.mapq${mapq}.pretext \
            --sortby length --sortorder descend --mapq ${mapq}
done
