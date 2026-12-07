# 4. Manual curation: dual vs separate haplotypes

The analysis branches after YaHS scaffolding:
- **A. Dual curation:** hap1 and hap2 scaffolds combined into one FASTA, Hi-C reads mapped once,
  one contact map with both haplotypes so homologous chromosomes can be curated side by side.
- **B. Separate curation:** Hi-C reads mapped to each haplotype's scaffolds on their own,
  one contact map per haplotype.

Both branches start from the same YaHS output and use the same mapping (`3a_map_hic.sh`, bwa-mem3)
and contact-map (`4a_pretext_map.sh`) steps.

## 0. Set up environment
```
PROJDIR=/data/Wilson_Lab/projects/Group_Genome_Assembly/Hemicordylus_capensis/
SCRIPTDIR=${PROJDIR}/scripts/Hemicordylus_capensis_genome
source myconda
mamba activate hic_env
cd $SCRIPTDIR && git pull
WORK=${PROJDIR}/analyses/hic_mapping
YAHS=${WORK}/yahs
CURATION=${PROJDIR}/analyses/curation
HIC_ACC=${PROJDIR}/reference_lists/HiC_Accessions.txt
HIC_READS=${PROJDIR}/data/assembly/HiC_reads
mkdir -p ${CURATION}/dual ${CURATION}/separate

# once: PretextMap and PretextGraph
mamba install -n hic_env -c conda-forge -c bioconda pretextmap pretextgraph
```

## 1. Scaffold each haplotype with YaHS
Uses the contig-level Hi-C alignments from `3_scaffolding.md`. Omni-C: no `-e` (no restriction enzyme).
```
sinteractive --cpus-per-task=4 --mem=128g --time=8:00:00
source myconda && mamba activate hic_env
mkdir -p ${YAHS} && cd ${YAHS}

for hap in hap1 hap2; do
    yahs -q 10 -o ${hap} \
        ${WORK}/bwa-mem3/index/${hap}.fa \
        ${WORK}/bwa-mem3/${hap}.bwa-mem3.hic.bam
done
# outputs: hap1_scaffolds_final.{fa,agp}, hap2_scaffolds_final.{fa,agp}
```

## 2. Combine haplotypes for dual curation
YaHS names scaffolds `scaffold_1`, `scaffold_2`, ... in both haplotypes, so add a haplotype suffix first.
```
cd ${YAHS}
sed 's/^>\(\S*\).*/>\1_hap1/' hap1_scaffolds_final.fa >  hap1_hap2_scaffolds.fa
sed 's/^>\(\S*\).*/>\1_hap2/' hap2_scaffolds_final.fa >> hap1_hap2_scaffolds.fa
```

## 3. Map Hi-C reads to the scaffolds
```
# A. dual curation
sbatch ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${YAHS}/hap1_hap2_scaffolds.fa hap1_hap2_scaffolds \
    ${HIC_ACC} ${HIC_READS} ${WORK}

# B. separate curation
for hap in hap1 hap2; do
    sbatch ${SCRIPTDIR}/3a_map_hic.sh bwa-mem3 ${YAHS}/${hap}_scaffolds_final.fa ${hap}_scaffolds_final \
        ${HIC_ACC} ${HIC_READS} ${WORK}
done
```

## 4. Make Pretext contact maps
One map per BAM at MAPQ 0 and MAPQ 10.
In the combined map, reads in regions where hap1 and hap2 are identical have MAPQ 0,
so the MAPQ 0 map is the one that shows contacts between homologous chromosomes.
```
# A. dual curation
sbatch ${SCRIPTDIR}/4a_pretext_map.sh ${WORK}/bwa-mem3/hap1_hap2_scaffolds.bwa-mem3.hic.bam ${CURATION}/dual

# B. separate curation
for hap in hap1 hap2; do
    sbatch ${SCRIPTDIR}/4a_pretext_map.sh ${WORK}/bwa-mem3/${hap}_scaffolds_final.bwa-mem3.hic.bam ${CURATION}/separate
done
```
Outputs: `<name>.bwa-mem3.mapq0.pretext` and `<name>.bwa-mem3.mapq10.pretext`.

## 4b. Add contig-edge tracks
```
for mapq in 0 10; do
    bash ${SCRIPTDIR}/4b_pretext_tracks.sh ${CURATION}/dual/hap1_hap2_scaffolds.bwa-mem3.mapq${mapq}.pretext \
        ${YAHS}/hap1_scaffolds_final.agp:_hap1 ${YAHS}/hap2_scaffolds_final.agp:_hap2
done
```
## 5. Curate in PretextView
- A. Load `${CURATION}/dual/hap1_hap2_scaffolds.bwa-mem3.mapq0.pretext`; pair homologous chromosomes
  (Pixel Sort), check the karyotype, then curate both haplotypes together.
- B. Load `${CURATION}/separate/hap1_scaffolds_final.bwa-mem3.mapq*.pretext` and the hap2 maps,
  and curate each haplotype on its own.
