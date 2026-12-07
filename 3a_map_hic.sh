#!/bin/bash
#SBATCH --job-name=hic_map
#SBATCH --cpus-per-task=48
#SBATCH --mem=128g
#SBATCH --time=72:00:00
#SBATCH --gres=lscratch:800
#SBATCH --mail-type=FAIL,END
#SBATCH --output=%x_%j.out

if [ $# -lt 6 ]; then
    echo "Maps Hi-C reads to one assembly FASTA, removes duplicates, and sorts the BAM by read name for YaHS."
    echo ""
    echo "Usage: sbatch 3a_map_hic.sh ALIGNER FASTA NAME HIC_ACCESSIONS HIC_READS_DIR OUTPUT_DIR [MAX_PAIRS]"
    echo "  ALIGNER         bwa-mem2 or bwa-mem3"
    echo "  FASTA           assembly to map to, e.g. a hifiasm haplotype or YaHS scaffolds"
    echo "  NAME            short name used for output files, e.g. hap1"
    echo "  HIC_ACCESSIONS  text file with one SRA run accession per line"
    echo "  HIC_READS_DIR   folder with <run>_out/<run>_1.fastq and <run>_2.fastq (from 0a_download_sra.sh)"
    echo "  OUTPUT_DIR      results go in OUTPUT_DIR/<aligner>/"
    echo "  MAX_PAIRS       optional: map only the first N read pairs, for benchmarking (default 0 = all)"
    echo ""
    echo "Output: OUTPUT_DIR/<aligner>/<NAME>.<aligner>.hic.bam"
    exit 1
fi

source myconda
mamba activate hic_env
set -eo pipefail

ALIGNER=$1
FASTA=$2
NAME=$3
ACCESSIONS=$4
READS=$5
OUT=$6/${ALIGNER}
MAX_PAIRS=${7:-0}
TMP=/lscratch/${SLURM_JOB_ID}

LABEL=${NAME}.${ALIGNER}
if [ ${MAX_PAIRS} -gt 0 ]; then LABEL=${LABEL}.sub${MAX_PAIRS}; fi

mkdir -p ${OUT}/index

# Read 1 and read 2 FASTQs for every Hi-C run
R1=$(for run in $(cat ${ACCESSIONS}); do ls ${READS}/${run}_out/${run}_1.fastq*; done)
R2=$(for run in $(cat ${ACCESSIONS}); do ls ${READS}/${run}_out/${run}_2.fastq*; done)

# Index the assembly (skipped if this aligner already indexed it)
IDX=${OUT}/index/${NAME}.fa
if [ ! -f ${IDX}.fai ]; then
    ln -sf $(realpath ${FASTA}) ${IDX}
    /usr/bin/time -v -o ${IDX}.index_time.txt ${ALIGNER} index ${IDX}
    samtools faidx ${IDX}
fi

# Map. Hi-C mates come from two distant loci, so turn off the paired-end assumptions:
#   -S  skip mate rescue
#   -P  skip pairing (mates are aligned independently)
#   -5  make the 5'-most piece of a split (ligation-junction) read the primary alignment
# zcat -f reads plain or gzipped FASTQ; awk stops after MAX_PAIRS reads (4 lines each) if set.
# /usr/bin/time records wall time and peak memory for the bwa-mem2 vs bwa-mem3 comparison.
/usr/bin/time -v -o ${OUT}/${LABEL}.map_time.txt \
    ${ALIGNER} mem -5SP -t ${SLURM_CPUS_PER_TASK} ${IDX} \
        <(zcat -f ${R1} | awk -v n=${MAX_PAIRS} 'n > 0 && NR > 4*n {exit} {print}') \
        <(zcat -f ${R2} | awk -v n=${MAX_PAIRS} 'n > 0 && NR > 4*n {exit} {print}') \
    | samtools view -b -o ${TMP}/raw.bam -

# Add mate tags, sort by position, remove PCR/optical duplicates, then sort by read name
# (YaHS needs a name-sorted BAM). -u passes uncompressed data between steps to save time.
samtools fixmate -@ 8 -m -u ${TMP}/raw.bam - \
    | samtools sort -@ 8 -m 2G -u -T ${TMP}/coord - \
    | samtools markdup -@ 8 -r -s -u -f ${OUT}/${LABEL}.markdup_stats.txt - - \
    | samtools sort -n -@ 8 -m 2G -T ${TMP}/name -o ${OUT}/${LABEL}.hic.bam -

samtools flagstat -@ 8 ${OUT}/${LABEL}.hic.bam > ${OUT}/${LABEL}.flagstat.txt
