# 2. 

## 0. Set up environment
```
PROJDIR=/data/Wilson_Lab/projects/Group_Genome_Assembly/Hemicordylus_capensis/
SCRIPTDIR=${PROJDIR}/scripts/Hemicordylus_capensis_genome
source myconda
mamba activate hifi_env
cd $SCRIPTDIR && git pull
WORK=${PROJDIR}/analyses/hifiasm
mkdir -p ${WORK}
cd ${WORK}
```

## Run HiFiasm
```
sbatch ${SCRIPTDIR}/2a_run_hifi.sh \
    ${PROJDIR}/reference_lists/HiFi_Accessions.txt ${PROJDIR}/data/assembly/HiFi_reads_Q20 \
    ${PROJDIR}/reference_lists/HiC_Accessions.txt ${PROJDIR}/data/assembly/HiC_reads \
    ${PROJDIR}/analyses/hifiasm hifi_env
```

## Assess output
```
samtools faidx Hemicordylus_capensis_11-09-26.asm.hic.hap1.p_ctg.fa

seqkit stats Hemicordylus_capensis_11-09-26.asm.hic.hap1.p_ctg.fa

assembly-stats Hemicordylus_capensis_11-09-26.asm.hic.hap1.p_ctg.fa

stats.sh Hemicordylus_capensis_11-09-26.asm.hic.hap1.p_ctg.fa
```
### Stats output

**Assembly:** `Hemicordylus_capensis_11-09-26.asm.hic.hap1.p_ctg.fa`

#### seqkit

| File | Format | Type | num_seqs | sum_len | min_len | avg_len | max_len |
|------|--------|------|---------:|--------:|--------:|--------:|--------:|
| Hemicordylus_capensis_11-09-26.asm.hic.hap1.p_ctg.fa | FASTA | DNA | 255 | 2,307,442,673 | 5,088 | 9,048,794.8 | 214,916,883 |

#### assembly-stats

| Metric | Value |
|--------|------:|
| Sum | 2,307,442,673 |
| n | 255 |
| Average | 9,048,794.80 |
| Largest | 214,916,883 |
| N_count | 0 |
| Gaps | 0 |

| Nx | Length (bp) | n |
|----|------------:|--:|
| N50 | 60,326,486 | 9 |
| N60 | 49,616,397 | 14 |
| N70 | 33,643,087 | 19 |
| N80 | 25,054,940 | 27 |
| N90 | 12,469,254 | 40 |
| N100 | 5,088 | 255 |

#### stats.sh

**Base composition**

| A | C | G | T | N | IUPAC | Other | GC | GC_stdev |
|---|---|---|---|---|-------|-------|----|----------|
| 0.2757 | 0.2244 | 0.2244 | 0.2755 | 0.0000 | 0.0000 | 0.0000 | 0.4488 | 0.1160 |

**Summary**

| Metric | Scaffold | Contig |
|--------|---------:|-------:|
| Total count | 255 | 255 |
| Sequence total | 2307.443 Mb | 2307.443 Mb (0.000% gap) |
| N/L50 | 9 / 60.326 Mbp | 9 / 60.326 Mbp |
| N/L90 | 40 / 12.469 Mbp | 40 / 12.469 Mbp |
| Max length | 214.917 Mbp | 214.917 Mbp |

| Metric | Value |
|--------|------:|
| Number of scaffolds > 50 KB | 172 |
| % main genome in scaffolds > 50 KB | 99.91% |

**Length distribution**

| Minimum Scaffold Length | Number of Scaffolds | Number of Contigs | Total Scaffold Length | Total Contig Length | Scaffold Contig Coverage |
|------------------------:|--------------------:|------------------:|----------------------:|--------------------:|-------------------------:|
| All | 255 | 255 | 2,307,442,673 | 2,307,442,673 | 100.00% |
| 5 Kbp | 255 | 255 | 2,307,442,673 | 2,307,442,673 | 100.00% |
| 10 Kbp | 253 | 253 | 2,307,431,584 | 2,307,431,584 | 100.00% |
| 25 Kbp | 208 | 208 | 2,306,626,885 | 2,306,626,885 | 100.00% |
| 50 Kbp | 172 | 172 | 2,305,358,878 | 2,305,358,878 | 100.00% |
| 100 Kbp | 136 | 136 | 2,302,817,493 | 2,302,817,493 | 100.00% |
| 250 Kbp | 112 | 112 | 2,298,957,651 | 2,298,957,651 | 100.00% |
| 500 Kbp | 101 | 101 | 2,294,798,085 | 2,294,798,085 | 100.00% |
| 1 Mbp | 84 | 84 | 2,283,280,842 | 2,283,280,842 | 100.00% |
| 2.5 Mbp | 66 | 66 | 2,252,609,096 | 2,252,609,096 | 100.00% |
| 5 Mbp | 57 | 57 | 2,222,095,174 | 2,222,095,174 | 100.00% |
| 10 Mbp | 43 | 43 | 2,122,820,923 | 2,122,820,923 | 100.00% |
| 25 Mbp | 27 | 27 | 1,846,817,001 | 1,846,817,001 | 100.00% |
| 50 Mbp | 13 | 13 | 1,376,696,291 | 1,376,696,291 | 100.00% |
| 100 Mbp | 6 | 6 | 927,402,353 | 927,402,353 | 100.00% |
```