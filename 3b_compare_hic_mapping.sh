#!/bin/bash
#SBATCH --job-name=hic_compare
#SBATCH --cpus-per-task=8
#SBATCH --mem=32g
#SBATCH --time=12:00:00
#SBATCH --gres=lscratch:200
#SBATCH --mail-type=FAIL,END
#SBATCH --output=%x_%j.out

if [ $# -lt 2 ]; then
    echo "Compares bwa-mem2 and bwa-mem3 Hi-C mapping of hap1 and hap2 from 3a_map_hic.sh."
    echo ""
    echo "Usage: sbatch 3b_compare_hic_mapping.sh MAPPING_DIR OUTPUT_DIR [MAX_PAIRS]"
    echo "  MAPPING_DIR  the OUTPUT_DIR given to 3a_map_hic.sh (contains bwa-mem2/ and bwa-mem3/)"
    echo "  OUTPUT_DIR   where the comparison is written"
    echo "  MAX_PAIRS    the MAX_PAIRS given to 3a_map_hic.sh, e.g. 20000000 (default 0 = full runs)"
    echo ""
    echo "Output: OUTPUT_DIR/<hap>[.sub<MAX_PAIRS>].compare.txt with run time, peak memory,"
    echo "        duplicates, flagstat, and how often both aligners placed read 1 in the same spot."
    exit 1
fi

source myconda
mamba activate hic_env
set -eo pipefail
export LC_ALL=C   # byte-order sorting, needed for sort | join

MAPPING=$1
OUT=$2
MAX_PAIRS=${3:-0}
TMP=/lscratch/${SLURM_JOB_ID}

SUFFIX=""
if [ ${MAX_PAIRS} -gt 0 ]; then SUFFIX=.sub${MAX_PAIRS}; fi

mkdir -p ${OUT}

for hap in hap1 hap2; do
    A=${MAPPING}/bwa-mem2/${hap}.bwa-mem2${SUFFIX}
    B=${MAPPING}/bwa-mem3/${hap}.bwa-mem3${SUFFIX}

    # Where each aligner placed read 1 of each pair (primary, MAPQ >= 10): read name, contig, position
    samtools view -@ 4 -F 0x904 -f 64 -q 10 ${A}.hic.bam | cut -f 1,3,4 | sort -k1,1 -S 8G -T ${TMP} > ${TMP}/a.txt
    samtools view -@ 4 -F 0x904 -f 64 -q 10 ${B}.hic.bam | cut -f 1,3,4 | sort -k1,1 -S 8G -T ${TMP} > ${TMP}/b.txt

    # Reads placed by both aligners: name, contig_a, pos_a, contig_b, pos_b
    join ${TMP}/a.txt ${TMP}/b.txt > ${TMP}/both.txt

    {
        echo "=== ${hap}: bwa-mem2 vs bwa-mem3 ==="
        echo ""
        echo "--- Mapping time and peak memory ---"
        grep -H -E "Elapsed|Maximum resident" ${A}.map_time.txt ${B}.map_time.txt
        echo ""
        echo "--- Duplicates ---"
        grep -H "DUPLICATE PAIR" ${A}.markdup_stats.txt ${B}.markdup_stats.txt
        echo ""
        echo "--- flagstat (bwa-mem2 | bwa-mem3) ---"
        paste ${A}.flagstat.txt ${B}.flagstat.txt
        echo ""
        echo "--- Read 1 placement, MAPQ >= 10 ---"
        echo "placed by bwa-mem2:                 $(wc -l < ${TMP}/a.txt)"
        echo "placed by bwa-mem3:                 $(wc -l < ${TMP}/b.txt)"
        echo "placed by both:                     $(wc -l < ${TMP}/both.txt)"
        echo "both on same contig, within 10 bp:  $(awk '$2 == $4 && ($3 - $5)^2 <= 100' ${TMP}/both.txt | wc -l)"
    } > ${OUT}/${hap}${SUFFIX}.compare.txt
done
