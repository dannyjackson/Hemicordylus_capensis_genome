#!/usr/bin/env bash
#SBATCH --job-name=hic_map
#SBATCH --cpus-per-task=48
#SBATCH --mem=128g
#SBATCH --time=72:00:00
#SBATCH --gres=lscratch:800
#SBATCH --mail-type=FAIL,END

set -euo pipefail

if [[ $# -lt 5 || $# -gt 7 ]]; then
    echo "Usage: bash $0 ALIGNER ASSEMBLY HIC_ACCESSIONS HIC_READS_DIR OUTPUT_DIR [CONDA_ENV] [MAX_PAIRS]" >&2
    echo "  ALIGNER is bwa-mem2 or bwa-mem3." >&2
    echo "  ASSEMBLY is either:" >&2
    echo "    - the hifiasm path and prefix given to 2a_run_hifi.sh, e.g." >&2
    echo "      analyses/hifiasm/Hemicordylus_capensis_11-09-26; reads are mapped to" >&2
    echo "      <prefix>.asm.hic.hap1.p_ctg.fa and <prefix>.asm.hic.hap2.p_ctg.fa (one array task each); or" >&2
    echo "    - an uncompressed FASTA file, e.g. combined hap1 + hap2 scaffolds (one array task," >&2
    echo "      outputs named after the file: hap1_hap2_scaffolds.fa -> hap1_hap2_scaffolds.<aligner>.hic.bam)." >&2
    echo "  CONDA_ENV defaults to the env active at submission (\$CONDA_DEFAULT_ENV)." >&2
    echo "  MAX_PAIRS maps only the first N read pairs, for benchmarking (default 0 = all)." >&2
    exit 1
fi

aligner=$1
assembly=$2
hic_accession_file=$(realpath "$3")
hic_reads_dir=$(realpath "$4")
mkdir -p "$5"
output_dir=$(cd "$5" && pwd -P)
conda_env=${6:-${CONDA_DEFAULT_ENV:-}}
max_pairs=${7:-0}

case $aligner in
    bwa-mem2|bwa-mem3) ;;
    *)
        echo "ALIGNER must be bwa-mem2 or bwa-mem3; found: $aligner" >&2
        exit 1
        ;;
esac

[[ $max_pairs =~ ^[0-9]+$ ]] || {
    echo "MAX_PAIRS must be a whole number; found: $max_pairs" >&2
    exit 1
}

[[ -f "$hic_accession_file" ]] || {
    echo "Accession file not found: $hic_accession_file" >&2
    exit 1
}

[[ -d "$hic_reads_dir" ]] || {
    echo "Reads directory not found: $hic_reads_dir" >&2
    exit 1
}

if [[ -f "$assembly" ]]; then
    # A single FASTA file: one array task, outputs named after the file.
    [[ -s "$assembly" && $assembly != *.gz ]] || {
        echo "ASSEMBLY FASTA must be a non-empty, uncompressed file: $assembly" >&2
        exit 1
    }
    assembly=$(realpath "$assembly")
    fasta_name=$(basename "$assembly")
    haps=( "${fasta_name%.*}" )
    hap_fastas=( "$assembly" )
else
    # Haplotype-resolved contigs written by 2a_run_hifi.sh (hifiasm in Hi-C mode).
    assembly=${assembly%.asm}
    haps=( hap1 hap2 )
    hap_fastas=()
    for hap in "${haps[@]}"; do
        fa="${assembly}.asm.hic.${hap}.p_ctg.fa"
        [[ -s "$fa" ]] || {
            echo "Haplotype FASTA not found: $fa" >&2
            echo "(ASSEMBLY is neither an existing FASTA file nor a hifiasm prefix with hap1/hap2 output.)" >&2
            exit 1
        }
        hap_fastas+=( "$(realpath "$fa")" )
    done
fi

# Ignore blank lines and lines beginning with #.
mapfile -t hic_runs < <(
    awk '{ sub(/\r$/, ""); if (NF && $1 !~ /^#/) print $1 }' "$hic_accession_file"
)

if (( ${#hic_runs[@]} == 0 )); then
    echo "No accessions found in $hic_accession_file" >&2
    exit 1
fi

# Return the first existing file among the given paths (plain or gzipped FASTQ).
first_existing() {
    local p
    for p in "$@"; do
        [[ -f "$p" ]] && { echo "$p"; return 0; }
    done
    return 1
}

# FASTQ files written by 0a_download_sra.sh:
#   READS_DIR/<run>_out/<run>_1.fastq[.gz] and <run>_2.fastq[.gz]
hic_r1=()
hic_r2=()
for run in "${hic_runs[@]}"; do
    r1=$(first_existing "$hic_reads_dir/${run}_out/${run}_1.fastq" \
                        "$hic_reads_dir/${run}_out/${run}_1.fastq.gz") || {
        echo "No Hi-C read 1 FASTQ found for $run in $hic_reads_dir/${run}_out" >&2
        exit 1
    }
    r2=$(first_existing "$hic_reads_dir/${run}_out/${run}_2.fastq" \
                        "$hic_reads_dir/${run}_out/${run}_2.fastq.gz") || {
        echo "No Hi-C read 2 FASTQ found for $run in $hic_reads_dir/${run}_out" >&2
        exit 1
    }
    hic_r1+=( "$r1" )
    hic_r2+=( "$r2" )
done

# Submit the array (one task per haplotype) when launched from the command line.
if [[ -z ${SLURM_ARRAY_TASK_ID:-} ]]; then
    if [[ -z $conda_env || $conda_env == base ]]; then
        echo "No conda env given or active; pass one, e.g. hifi_env, as the 6th argument." >&2
        exit 1
    fi

    echo "Assembly FASTA(s):"
    printf '  %s\n' "${hap_fastas[@]}"
    echo "Hi-C input (${#hic_runs[@]} run(s)):"
    printf '  %s\n' "${hic_r1[@]}" "${hic_r2[@]}"
    (( max_pairs > 0 )) && echo "Mapping only the first $max_pairs read pairs."

    mkdir -p "$output_dir/logs"
    script_path=$(realpath "$0")

    echo "Submitting ${#haps[@]} task(s) with $aligner using conda env: $conda_env"
    sbatch \
        --array="1-${#haps[@]}" \
        --job-name="hic_${aligner}" \
        --output="$output_dir/logs/%x_%A_%a.out" \
        --error="$output_dir/logs/%x_%A_%a.err" \
        "$script_path" "$aligner" "$assembly" "$hic_accession_file" \
        "$hic_reads_dir" "$output_dir" "$conda_env" "$max_pairs"
    exit
fi

# Activate the conda env inside each array task.
# conda/mamba activation scripts reference unset variables, so relax -u around them.
set +u
source myconda
mamba activate "$conda_env"
set -u

for tool in "$aligner" samtools; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "$tool not found in conda env: $conda_env" >&2
        exit 1
    }
done
aligner_version=$("$aligner" version 2>/dev/null | head -n 1 || true)
echo "Using $aligner ${aligner_version:-(version unknown)} and $(samtools --version | head -n 1) from ${CONDA_PREFIX:-PATH}"
# bwa-mem3 also reports the SIMD tier and allocator it picked for this node.
"$aligner" version 2>/dev/null | tail -n +2 | sed 's/^/  /' || true

hap=${haps[$((SLURM_ARRAY_TASK_ID - 1))]}
hap_fasta=${hap_fastas[$((SLURM_ARRAY_TASK_ID - 1))]}

threads=${SLURM_CPUS_PER_TASK:-48}
st_threads=$(( threads < 8 ? threads : 8 ))
# Two sorts can hold data at once (coordinate, then name), so give each ~35% of the job.
job_mem_mb=${SLURM_MEM_PER_NODE:-131072}
sort_mem_mb=$(( job_mem_mb * 35 / 100 / st_threads ))

label="${hap}.${aligner}"
(( max_pairs > 0 )) && label="${label}.sub${max_pairs}"

aligner_dir="$output_dir/$aligner"
mkdir -p "$aligner_dir"

# Index in OUTPUT_DIR/<aligner>/index rather than next to the hifiasm output:
# bwa-mem2 and bwa-mem3 write files with the same names, and their formats are not
# guaranteed to match. flock stops two jobs from building the same index at once.
idx_dir="$aligner_dir/index"
mkdir -p "$idx_dir"
idx="$idx_dir/${hap}.fa"
ln -sfn "$hap_fasta" "$idx"
(
    flock 9
    # Rebuild if there is no finished index, or the FASTA has changed since it was built.
    if [[ ! -f "${idx}.index.done" || "$hap_fasta" -nt "${idx}.index.done" ]]; then
        echo "Indexing $hap_fasta with $aligner"
        SECONDS=0
        "$aligner" index "$idx"
        samtools faidx "$idx"
        echo "$SECONDS" > "${idx}.index.done"
        echo "Index built in ${SECONDS}s"
    else
        echo "Using existing $aligner index: $idx"
    fi
) 9> "${idx}.lock"

# Large intermediate BAMs go on local scratch (wiped when the job ends).
work_dir="/lscratch/${SLURM_JOB_ID}"
if [[ ! -d "$work_dir" ]]; then
    work_dir="$aligner_dir/tmp_${label}_${SLURM_JOB_ID}"
    mkdir -p "$work_dir"
fi

# Stream one mate's FASTQs from every run; with MAX_PAIRS, keep only the first N reads.
stream_reads() {
    local f
    for f in "$@"; do
        if [[ $f == *.gz ]]; then zcat "$f"; else cat "$f"; fi
    done | if (( max_pairs > 0 )); then head -n $(( max_pairs * 4 )); else cat; fi
}

raw_bam="$work_dir/${label}.raw.bam"
[[ -e "$raw_bam" ]] && rm -f "$raw_bam"
out_bam="$aligner_dir/${label}.hic.bam"
time_file="$aligner_dir/${label}.map_time.txt"

echo "Array task $SLURM_ARRAY_TASK_ID: mapping Hi-C reads to $hap with $aligner ($threads threads)"

# Hi-C mates come from two distant loci, so turn off the paired-end assumptions:
#   -S  skip mate rescue
#   -P  skip pairing (mates are aligned independently)
#   -5  make the 5'-most piece of a split (ligation-junction) read the primary alignment
# The aligner alone is timed (wall time and peak memory) for the bwa-mem2 vs bwa-mem3 comparison.
timer=()
[[ -x /usr/bin/time ]] && timer=( /usr/bin/time -v -o "$time_file" )

SECONDS=0
"${timer[@]}" "$aligner" mem -5SP -t "$threads" "$idx" \
        <(stream_reads "${hic_r1[@]}") \
        <(stream_reads "${hic_r2[@]}") \
    | samtools view -@ 4 -b -1 -o "$raw_bam" -
map_seconds=$SECONDS
echo "Mapping finished in ${map_seconds}s"

# Add mate tags, coordinate-sort, remove PCR/optical duplicates, then sort by read name.
# YaHS applies its -q mapping-quality filter only to a BAM sorted by read name.
echo "Marking and removing duplicates; sorting by read name"
SECONDS=0
samtools fixmate -@ "$st_threads" -m -u "$raw_bam" - \
    | samtools sort -@ "$st_threads" -m "${sort_mem_mb}M" -u -T "$work_dir/${label}.coord" - \
    | samtools markdup -@ "$st_threads" -r -u -s -f "$aligner_dir/${label}.markdup_stats.txt" - - \
    | samtools sort -n -@ "$st_threads" -m "${sort_mem_mb}M" -T "$work_dir/${label}.name" \
        -O bam -o "${out_bam}.tmp" -
mv "${out_bam}.tmp" "$out_bam"
post_seconds=$SECONDS
echo "Wrote $out_bam (post-processing took ${post_seconds}s)"

samtools flagstat -@ "$st_threads" "$out_bam" > "$aligner_dir/${label}.flagstat.txt"

# Summary row for comparing aligners.
# Input pairs: primary records in the raw BAM (one per read, mapped or not) / 2.
input_pairs=$(( $(samtools view -c -@ "$st_threads" -F 0x900 "$raw_bam") / 2 ))
dup_pairs=$(awk -F': ' '$1 == "DUPLICATE PAIR" { print $2 / 2 }' "$aligner_dir/${label}.markdup_stats.txt")
# Usable contacts: pairs left after deduplication with both mates mapped at MAPQ >= 10.
# The BAM is sorted by read name, so the two mates of a pair are adjacent.
read -r q10_reads q10_pairs < <(
    samtools view -@ "$st_threads" -F 0x904 -q 10 "$out_bam" \
        | awk '{ n++; if ($1 == prev) p++; prev = $1 } END { print n + 0, p + 0 }'
)
max_rss_kb=NA
[[ -s $time_file ]] && max_rss_kb=$(awk -F': ' '/Maximum resident set size/ { print $2 }' "$time_file")

summary="$aligner_dir/${label}.summary.tsv"
{
    printf 'haplotype\taligner\taligner_version\tmax_pairs\tthreads\tmap_wall_s\tmap_max_rss_kb\tpostprocess_wall_s\tinput_pairs\tduplicate_pairs\tpct_duplicate\tmapq10_reads\tmapq10_pairs\tpct_pairs_usable\n'
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$hap" "$aligner" "${aligner_version:-NA}" "$max_pairs" "$threads" \
        "$map_seconds" "$max_rss_kb" "$post_seconds" \
        "$input_pairs" "${dup_pairs:-NA}" \
        "$(awk -v d="${dup_pairs:-0}" -v n="$input_pairs" 'BEGIN { printf "%.2f", n ? 100 * d / n : 0 }')" \
        "$q10_reads" "$q10_pairs" \
        "$(awk -v p="$q10_pairs" -v n="$input_pairs" 'BEGIN { printf "%.2f", n ? 100 * p / n : 0 }')"
} > "$summary"
echo "Wrote $summary"

# Local scratch is wiped automatically; clean up the fallback work directory.
[[ $work_dir == /lscratch/* ]] || rm -rf "$work_dir"
