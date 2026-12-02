# 3. Hi-C scaffolding

Stages:
1. Benchmark bwa-mem2 and bwa-mem3 on a subset of Hi-C read pairs.
2. Map all Hi-C reads to each hifiasm haplotype (hap1, hap2) with the chosen aligner.

Hi-C mates come from two distant loci, so `3a_map_hic.sh` maps with `-5SP`:
`-S` skips mate rescue, `-P` skips pairing, and `-5` keeps the 5' piece of reads that
span a ligation junction as the primary alignment. It then removes duplicates with
`samtools fixmate -m | sort | markdup -r` and sorts the BAM by read name for YaHS.

## 0. Set up environment
```
PROJDIR=/data/Wilson_Lab/projects/Group_Genome_Assembly/Hemicordylus_capensis/
SCRIPTDIR=${PROJDIR}/scripts/Hemicordylus_capensis_genome
source myconda
mamba activate hic_env
cd $SCRIPTDIR && git pull
WORK=${PROJDIR}/analyses/hic_mapping
mkdir -p ${WORK}
cd ${WORK}

# Prefix used by 2a_run_hifi.sh; find it with:
#   ls ${PROJDIR}/analyses/hifiasm/*.asm.hic.hap*.p_ctg.fa
HIFIASM_PREFIX=${PROJDIR}/analyses/hifiasm/Hemicordylus_capensis_11-09-26
```

## 1. Benchmark bwa-mem2 vs bwa-mem3 (20 million read pairs)
```
bash ${SCRIPTDIR}/3a_map_hic.sh bwa-mem2 ${HIFIASM_PREFIX} \
    ${PROJDIR}/reference_lists/HiC_Accessions.txt ${PROJDIR}/data/assembly/HiC_reads \
    ${WORK} hic_env 20000000

bash ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${HIFIASM_PREFIX} \
    ${PROJDIR}/reference_lists/HiC_Accessions.txt ${PROJDIR}/data/assembly/HiC_reads \
    ${WORK} hic_env 20000000

# Combine the per-run summaries
head -n 1 ${WORK}/bwa-mem2/hap1.bwa-mem2.sub20000000.summary.tsv > ${WORK}/hic_mapping_benchmark.tsv
tail -q -n +2 ${WORK}/bwa-mem*/*.sub20000000.summary.tsv >> ${WORK}/hic_mapping_benchmark.tsv
column -t ${WORK}/hic_mapping_benchmark.tsv

# Index build times (seconds)
cat ${WORK}/bwa-mem*/index/*.index.done

## 3. Compare the output of bwa-mem2 with bwa-mem3
bash ${SCRIPTDIR}/3b_compare_hic_mapping.sh ${WORK} ${WORK}/compare hic_env 20000000
```

## 2. Map all Hi-C reads
```
bash ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${HIFIASM_PREFIX} \
    ${PROJDIR}/reference_lists/HiC_Accessions.txt ${PROJDIR}/data/assembly/HiC_reads \
    ${WORK} hic_env
```
## 3. Run YaHS
```
sinteractive --cpus-per-task=4 --mem=64g 

mamba activate hic_env
yahs --version     # check it's installed (it was in the hic_env create line)

mkdir -p ${WORK}/yahs && cd ${WORK}/yahs

for hap in hap1 hap2; do
    yahs -q 10 -o ${hap} \
        ${WORK}/bwa-mem3/index/${hap}.fa \
        ${WORK}/bwa-mem3/${hap}.bwa-mem3.hic.bam
done
```
Rename and index scaffolds
```
sed 's/^>\(\S*\).*/>\1_hap1/' hap1_scaffolds_final.fa >  hap1_hap2_scaffolds.fa
sed 's/^>\(\S*\).*/>\1_hap2/' hap2_scaffolds_final.fa >> hap1_hap2_scaffolds.fa
samtools faidx hap1_hap2_scaffolds.fa
```
## 4. Map all Hi-C reads to scaffolds
```
# for dual curation
bash ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${PROJDIR}/analyses/hic_mapping/yahs/hap1_hap2_scaffolds.fa \
    ${PROJDIR}/reference_lists/HiC_Accessions.txt ${PROJDIR}/data/assembly/HiC_reads \
    ${WORK} hic_env

# for single curation
bash ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${PROJDIR}/analyses/hic_mapping/yahs/hap1_scaffolds_final.fa \
    ${PROJDIR}/reference_lists/HiC_Accessions.txt ${PROJDIR}/data/assembly/HiC_reads \
    ${WORK} hic_env

bash ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${PROJDIR}/analyses/hic_mapping/yahs/hap2_scaffolds_final.fa \
    ${PROJDIR}/reference_lists/HiC_Accessions.txt ${PROJDIR}/data/assembly/HiC_reads \
    ${WORK} hic_env
```
## 5. Generate pretext files
```
# A. dual curation
bash ${SCRIPTDIR}/4a_pretext_map.sh ${CURATION}/dual hic_env \
    ${WORK}/bwa-mem3/hap1_hap2_scaffolds.bwa-mem3.hic.bam

# B. separate curation
bash ${SCRIPTDIR}/4a_pretext_map.sh ${CURATION}/separate hic_env \
    ${WORK}/bwa-mem3/hap1_scaffolds_final.bwa-mem3.hic.bam \
    ${WORK}/bwa-mem3/hap2_scaffolds_final.bwa-mem3.hic.bam
```