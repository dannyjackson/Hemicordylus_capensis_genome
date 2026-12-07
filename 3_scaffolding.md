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
HIC_ACC=${PROJDIR}/reference_lists/HiC_Accessions.txt
HIC_READS=${PROJDIR}/data/assembly/HiC_reads
```

## 1. Benchmark bwa-mem2 vs bwa-mem3 (20 million read pairs)
```
for aligner in bwa-mem2 bwa-mem3; do
    for hap in hap1 hap2; do
        sbatch ${SCRIPTDIR}/3a_map_hic.sh ${aligner} ${HIFIASM_PREFIX}.asm.hic.${hap}.p_ctg.fa ${hap} \
            ${HIC_ACC} ${HIC_READS} ${WORK} 20000000
    done
done

# Index build times and peak memory
grep -E "Elapsed|Maximum resident" ${WORK}/bwa-mem*/index/*.index_time.txt

# Compare the output of bwa-mem2 with bwa-mem3 (time, memory, duplicates, read placement)
sbatch ${SCRIPTDIR}/3b_compare_hic_mapping.sh ${WORK} ${WORK}/compare 20000000
cat ${WORK}/compare/hap*.sub20000000.compare.txt
```

## 2. Map all Hi-C reads
```
for hap in hap1 hap2; do
    sbatch ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${HIFIASM_PREFIX}.asm.hic.${hap}.p_ctg.fa ${hap} \
        ${HIC_ACC} ${HIC_READS} ${WORK}
done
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
YAHS=${WORK}/yahs

# for dual curation
sbatch ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${YAHS}/hap1_hap2_scaffolds.fa hap1_hap2_scaffolds \
    ${HIC_ACC} ${HIC_READS} ${WORK}

# for single curation
for hap in hap1 hap2; do
    sbatch ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${YAHS}/${hap}_scaffolds_final.fa ${hap}_scaffolds_final \
        ${HIC_ACC} ${HIC_READS} ${WORK}
done
```
## 4b. Add contig-edge tracks
The dual map's scaffold names carry the haplotype suffix from step 2, so pass the same suffix with each AGP.
```
CURATION=${PROJDIR}/analyses/curation

# A. dual curation
for mapq in 0 10; do
    bash ${SCRIPTDIR}/4b_pretext_tracks.sh ${CURATION}/dual/hap1_hap2_scaffolds.bwa-mem3.mapq${mapq}.pretext \
        ${YAHS}/hap1_scaffolds_final.agp:_hap1 ${YAHS}/hap2_scaffolds_final.agp:_hap2
done

# B. separate curation
for hap in hap1 hap2; do
    for mapq in 0 10; do
        bash ${SCRIPTDIR}/4b_pretext_tracks.sh ${CURATION}/separate/${hap}_scaffolds_final.bwa-mem3.mapq${mapq}.pretext \
            ${YAHS}/${hap}_scaffolds_final.agp
    done
done
```
Outputs: `<name>.tracks.pretext`. Load these in PretextView instead of the plain maps.

## 5. Generate pretext files
```

# A. dual curation
sbatch ${SCRIPTDIR}/4a_pretext_map.sh ${WORK}/bwa-mem3/hap1_hap2_scaffolds.bwa-mem3.hic.bam ${CURATION}/dual

# B. separate curation
for hap in hap1 hap2; do
    sbatch ${SCRIPTDIR}/4a_pretext_map.sh ${WORK}/bwa-mem3/${hap}_scaffolds_final.bwa-mem3.hic.bam ${CURATION}/separate
done
```
