#!/usr/bin/env bash
#SBATCH --job-name=pretext_map
#SBATCH --cpus-per-task=4
#SBATCH --mem=24g
#SBATCH --time=12:00:00
#SBATCH --mail-type=FAIL,END

set -euo pipefail

if [[ $# -lt 3 ]]; then
    echo "Usage: bash $0 OUTPUT_DIR CONDA_ENV HIC_BAM [HIC_BAM ...]" >&2
    echo "  HIC_BAM files are 3a_map_hic.sh outputs (<name>.<aligner>.hic.bam), e.g. the combined" >&2
    echo "    hap1 + hap2 scaffolds for dual curation, or each haplotype's scaffolds on its own." >&2
    echo "  One contact map is made per BAM at each MAPQ in PRETEXT_MAPQS (default \"0 10\"):" >&2
    echo "    OUTPUT_DIR/<name>.<aligner>.mapq<N>.pretext" >&2
    echo "  Set PRETEXT_OPTS to pass extra PretextMap options, e.g. PRETEXT_OPTS=--highRes." >&2
    exit 1
fi

mkdir -p "$1"
output_dir=$(cd "$1" && pwd -P)
conda_env=$2
shift 2

mapqs=( ${PRETEXT_MAPQS:-0 10} )
extra_opts=${PRETEXT_OPTS:-}

for q in "${mapqs[@]}"; do
    [[ $q =~ ^[0-9]+$ ]] || {
        echo "PRETEXT_MAPQS must be whole numbers; found: $q" >&2
        exit 1
    }
done

bams=()
for bam in "$@"; do
    [[ -s "$bam" ]] || {
        echo "BAM not found: $bam" >&2
        exit 1
    }
    bams+=( "$(realpath "$bam")" )
done

# One array task per (BAM, MAPQ) pair: task = bam_index * n_mapqs + mapq_index + 1
n_tasks=$(( ${#bams[@]} * ${#mapqs[@]} ))

# Submit the array when launched from the command line.
if [[ -z ${SLURM_ARRAY_TASK_ID:-} ]]; then
    if [[ -z $conda_env || $conda_env == base ]]; then
        echo "No conda env given; pass one, e.g. hic_env, as the 2nd argument." >&2
        exit 1
    fi

    echo "Contact maps to make:"
    for bam in "${bams[@]}"; do
        for q in "${mapqs[@]}"; do
            name=$(basename "$bam" .hic.bam)
            echo "  $output_dir/${name}.mapq${q}.pretext  <-  $bam"
        done
    done

    mkdir -p "$output_dir/logs"
    script_path=$(realpath "$0")

    echo "Submitting $n_tasks task(s) using conda env: $conda_env"
    sbatch \
        --array="1-${n_tasks}" \
        --export=ALL,PRETEXT_MAPQS="${mapqs[*]}",PRETEXT_OPTS="$extra_opts" \
        --output="$output_dir/logs/%x_%A_%a.out" \
        --error="$output_dir/logs/%x_%A_%a.err" \
        "$script_path" "$output_dir" "$conda_env" "${bams[@]}"
    exit
fi

# Activate the conda env inside each array task.
# conda/mamba activation scripts reference unset variables, so relax -u around them.
set +u
source myconda
mamba activate "$conda_env"
set -u

for tool in PretextMap samtools; do
    command -v "$tool" >/dev/null 2>&1 || {
        echo "$tool not found in conda env: $conda_env" >&2
        exit 1
    }
done
pretext_version=$(PretextMap < /dev/null 2>&1 | awk '/Version/ { print $NF; exit }')
echo "Using PretextMap ${pretext_version:-(version unknown)} and $(samtools --version | head -n 1) from ${CONDA_PREFIX:-PATH}"

task=$(( SLURM_ARRAY_TASK_ID - 1 ))
bam=${bams[$(( task / ${#mapqs[@]} ))]}
mapq=${mapqs[$(( task % ${#mapqs[@]} ))]}
name=$(basename "$bam" .hic.bam)
out="$output_dir/${name}.mapq${mapq}.pretext"

echo "Array task $SLURM_ARRAY_TASK_ID: contact map of $bam at MAPQ >= $mapq"

# PretextMap reads SAM from stdin and needs the header (-h) for sequence names and lengths.
# Scaffolds are ordered longest first; --mapq is always given because its default differs
# between versions (10 in 0.2.x, 0 in 1.x).
SECONDS=0
# shellcheck disable=SC2086  # PRETEXT_OPTS is a list of options
samtools view -h -@ "$(( ${SLURM_CPUS_PER_TASK:-4} - 1 ))" "$bam" \
    | PretextMap -o "${out}.tmp" --sortby length --sortorder descend --mapq "$mapq" $extra_opts
mv "${out}.tmp" "$out"

echo "Wrote $out in ${SECONDS}s"
