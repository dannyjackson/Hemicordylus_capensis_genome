#!/usr/bin/env bash
#SBATCH --job-name=hic_compare
#SBATCH --cpus-per-task=16
#SBATCH --mem=64g
#SBATCH --time=24:00:00
#SBATCH --gres=lscratch:400
#SBATCH --mail-type=FAIL,END

set -euo pipefail

if [[ $# -lt 2 || $# -gt 4 ]]; then
    echo "Usage: bash $0 MAPPING_DIR OUTPUT_DIR [CONDA_ENV] [MAX_PAIRS]" >&2
    echo "  MAPPING_DIR is the OUTPUT_DIR given to 3a_map_hic.sh (contains bwa-mem2/ and bwa-mem3/)." >&2
    echo "  CONDA_ENV defaults to the env active at submission (\$CONDA_DEFAULT_ENV)." >&2
    echo "  MAX_PAIRS selects which runs to compare: the value given to 3a_map_hic.sh" >&2
    echo "    (e.g. 20000000 for the benchmark subset; default 0 = the full runs)." >&2
    exit 1
fi

[[ -d "$1" ]] || {
    echo "Mapping directory not found: $1" >&2
    exit 1
}

mapping_dir=$(cd "$1" && pwd -P)
mkdir -p "$2"
output_dir=$(cd "$2" && pwd -P)
conda_env=${3:-${CONDA_DEFAULT_ENV:-}}
max_pairs=${4:-0}

[[ $max_pairs =~ ^[0-9]+$ ]] || {
    echo "MAX_PAIRS must be a whole number; found: $max_pairs" >&2
    exit 1
}

aligner_a=bwa-mem2
aligner_b=bwa-mem3
haps=( hap1 hap2 )

# Output names from 3a_map_hic.sh: <hap>.<aligner>[.sub<MAX_PAIRS>].hic.bam
suffix=""
(( max_pairs > 0 )) && suffix=".sub${max_pairs}"

for hap in "${haps[@]}"; do
    for aligner in "$aligner_a" "$aligner_b"; do
        for ext in hic.bam summary.tsv; do
            f="$mapping_dir/$aligner/${hap}.${aligner}${suffix}.${ext}"
            [[ -s "$f" ]] || {
                echo "Expected 3a_map_hic.sh output not found: $f" >&2
                exit 1
            }
        done
    done
done

# Submit a single job when launched from the command line (including from sinteractive,
# which also sets SLURM_JOB_ID). The submitted job is marked with COMPARE_SUBMITTED=1.
if [[ -z ${COMPARE_SUBMITTED:-} ]]; then
    if [[ -z $conda_env || $conda_env == base ]]; then
        echo "No conda env given or active; pass one, e.g. hic_env, as the 3rd argument." >&2
        exit 1
    fi

    mkdir -p "$output_dir/logs"
    script_path=$(realpath "$0")

    echo "Comparing $aligner_a and $aligner_b BAMs (${suffix:-full runs}) using conda env: $conda_env"
    sbatch \
        --export=ALL,COMPARE_SUBMITTED=1 \
        --output="$output_dir/logs/%x_%j.out" \
        --error="$output_dir/logs/%x_%j.err" \
        "$script_path" "$mapping_dir" "$output_dir" "$conda_env" "$max_pairs"
    exit
fi

# Activate the conda env inside the job.
# conda/mamba activation scripts reference unset variables, so relax -u around them.
set +u
source myconda
mamba activate "$conda_env"
set -u

command -v samtools >/dev/null 2>&1 || {
    echo "samtools not found in conda env: $conda_env" >&2
    exit 1
}
echo "Using $(samtools --version | head -n 1) from ${CONDA_PREFIX:-PATH}"

threads=${SLURM_CPUS_PER_TASK:-16}
st_threads=$(( threads < 8 ? threads : 8 ))
job_mem_mb=${SLURM_MEM_PER_NODE:-65536}
sort_mem_mb=$(( job_mem_mb * 40 / 100 ))

work_dir="/lscratch/${SLURM_JOB_ID:-}"
if [[ -z ${SLURM_JOB_ID:-} || ! -d "$work_dir" ]]; then
    work_dir="$output_dir/tmp_compare_$$"
    mkdir -p "$work_dir"
fi

export LC_ALL=C   # byte-order sorting, required for sort | join

# Read positions from a name-sorted BAM, one line per primary read:
#   read_name/mate  contig  pos  strand  mapq
# Unmapped reads get contig "*" (samtools otherwise copies the mate's position onto them).
read_table() {
    samtools view -@ "$st_threads" -F 0x900 "$1" \
        | awk 'BEGIN { OFS = "\t" }
               {
                   flag = $2
                   mate = (int(flag / 64) % 2) ? 1 : 2
                   if (int(flag / 4) % 2) { contig = "*"; pos = 0; strand = "."; mapq = 0 }
                   else { contig = $3; pos = $4; strand = (int(flag / 16) % 2) ? "-" : "+"; mapq = $5 }
                   print $1 "/" mate, contig, pos, strand, mapq
               }' \
        | sort -t $'\t' -k1,1 -S "${sort_mem_mb}M" --parallel="$st_threads" -T "$work_dir"
}

# Link counts between contigs from pairs with both mates at MAPQ >= 10.
# Name-sorted BAM, so the two mates of a pair are adjacent. Output: contig1 contig2 count
link_table() {
    samtools view -@ "$st_threads" -F 0x904 -q 10 "$1" \
        | awk 'BEGIN { OFS = "\t" }
               {
                   if ($1 == prev) {
                       a = prevc; b = $3
                       if (b < a) { t = a; a = b; b = t }
                       n[a "\t" b]++
                   }
                   prev = $1; prevc = $3
               }
               END { for (k in n) print k, n[k] }' \
        | sort -t $'\t' -k1,1 -k2,2
}

# 1. Side-by-side run summaries, with bwa-mem3 / bwa-mem2 ratios.
summary_out="$output_dir/compare${suffix}.run_summary.tsv"
{
    head -n 1 "$mapping_dir/$aligner_a/${haps[0]}.${aligner_a}${suffix}.summary.tsv"
    for hap in "${haps[@]}"; do
        for aligner in "$aligner_a" "$aligner_b"; do
            tail -n +2 "$mapping_dir/$aligner/${hap}.${aligner}${suffix}.summary.tsv"
        done
    done
} > "$summary_out"

ratio_out="$output_dir/compare${suffix}.speed_memory.tsv"
awk -F'\t' -v A="$aligner_a" -v B="$aligner_b" 'BEGIN { OFS = "\t" }
    NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
    {
        h = $col["haplotype"]; al = $col["aligner"]
        wall[h, al] = $col["map_wall_s"]; rss[h, al] = $col["map_max_rss_kb"]
        usable[h, al] = $col["pct_pairs_usable"]; haps[h] = 1
    }
    END {
        for (h in haps) {
            r = (wall[h, A] > 0) ? sprintf("%.2f", wall[h, B] / wall[h, A]) : "NA"
            ra = (rss[h, A] ~ /^[0-9]+$/) ? sprintf("%.1f", rss[h, A] / 1048576) : "NA"
            rb = (rss[h, B] ~ /^[0-9]+$/) ? sprintf("%.1f", rss[h, B] / 1048576) : "NA"
            print h, wall[h, A], wall[h, B], r, ra, rb, usable[h, A], usable[h, B]
        }
    }' "$summary_out" | sort > "${ratio_out}.body"
{
    printf 'haplotype\t%s_map_wall_s\t%s_map_wall_s\twall_ratio_%s_over_%s\t%s_max_rss_gb\t%s_max_rss_gb\t%s_pct_pairs_usable\t%s_pct_pairs_usable\n' \
        "$aligner_a" "$aligner_b" "$aligner_b" "$aligner_a" "$aligner_a" "$aligner_b" "$aligner_a" "$aligner_b"
    cat "${ratio_out}.body"
} > "$ratio_out"
rm -f "${ratio_out}.body"
echo "Wrote $summary_out"
echo "Wrote $ratio_out"

for hap in "${haps[@]}"; do
    bam_a="$mapping_dir/$aligner_a/${hap}.${aligner_a}${suffix}.hic.bam"
    bam_b="$mapping_dir/$aligner_b/${hap}.${aligner_b}${suffix}.hic.bam"
    prefix="$output_dir/${hap}${suffix}"

    # 2. Read-level concordance: where each read was placed by each aligner.
    echo "$hap: building read tables"
    read_table "$bam_a" > "$work_dir/${hap}.a.reads"
    read_table "$bam_b" > "$work_dir/${hap}.b.reads"

    echo "$hap: comparing read placements"
    # Full outer join on read_name/mate. Fields after the join:
    #   1 key | 2-5 A contig pos strand mapq | 6-9 B contig pos strand mapq ("NA" = absent)
    join -t $'\t' -a 1 -a 2 -e NA -o 0,1.2,1.3,1.4,1.5,2.2,2.3,2.4,2.5 \
            "$work_dir/${hap}.a.reads" "$work_dir/${hap}.b.reads" \
        | awk -F'\t' -v A="$aligner_a" -v B="$aligner_b" \
              -v sample="${prefix}.discordant_reads.sample.tsv" '
            BEGIN {
                OFS = "\t"
                print "read", A "_contig", A "_pos", A "_strand", A "_mapq",
                      B "_contig", B "_pos", B "_strand", B "_mapq", "category" > sample
            }
            function note(cat) {
                c[cat]++
                if (cat != "same_location" && cat != "both_unmapped" && shown[cat]++ < 200)
                    print $0, cat > sample
            }
            {
                total++
                if ($2 == "NA") { note("only_in_" B); next }      # removed as a duplicate by A, or absent
                if ($6 == "NA") { note("only_in_" A); next }
                ua = ($2 == "*"); ub = ($6 == "*")
                if (ua && ub) { note("both_unmapped"); next }
                if (ua) { note("mapped_only_by_" B); next }
                if (ub) { note("mapped_only_by_" A); next }
                d = $3 - $7; if (d < 0) d = -d
                if ($2 == $6 && $4 == $8 && d <= 10) {
                    note("same_location")
                    qa = ($5 >= 10); qb = ($9 >= 10)
                    if (qa && qb) q["both_mapq10"]++
                    else if (qa) q["mapq10_only_" A]++
                    else if (qb) q["mapq10_only_" B]++
                    else q["neither_mapq10"]++
                    dq = $5 - $9; if (dq < 0) dq = -dq
                    sumdq += dq; if (dq == 0) sameq++
                    nloc++
                } else if ($5 < 10 && $9 < 10) {
                    note("different_location_both_low_mapq")      # repeats: either placement is a guess
                } else {
                    note("different_location_mapq10")
                }
            }
            END {
                print "metric", "count", "pct"
                n = split("same_location different_location_mapq10 different_location_both_low_mapq " \
                          "mapped_only_by_" A " mapped_only_by_" B " both_unmapped only_in_" A " only_in_" B, cats, " ")
                for (i = 1; i <= n; i++)
                    printf "%s\t%d\t%.4f\n", cats[i], c[cats[i]], total ? 100 * c[cats[i]] / total : 0
                printf "total_reads\t%d\t100\n", total
                print "--- among reads at the same location ---", "", ""
                m = split("both_mapq10 mapq10_only_" A " mapq10_only_" B " neither_mapq10", qs, " ")
                for (i = 1; i <= m; i++)
                    printf "%s\t%d\t%.4f\n", qs[i], q[qs[i]], nloc ? 100 * q[qs[i]] / nloc : 0
                printf "identical_mapq\t%d\t%.4f\n", sameq, nloc ? 100 * sameq / nloc : 0
                printf "mean_abs_mapq_difference\t%.3f\t\n", nloc ? sumdq / nloc : 0
            }' > "${prefix}.read_concordance.tsv"
    rm -f "$work_dir/${hap}.a.reads" "$work_dir/${hap}.b.reads"
    echo "Wrote ${prefix}.read_concordance.tsv"
    echo "Wrote ${prefix}.discordant_reads.sample.tsv (up to 200 examples per category)"

    # 3. Contig-link concordance: the contact counts YaHS scaffolds from.
    echo "$hap: comparing contig-to-contig link counts"
    link_table "$bam_a" > "$work_dir/${hap}.a.links"
    link_table "$bam_b" > "$work_dir/${hap}.b.links"

    links="${prefix}.contig_links.tsv"
    {
        printf 'contig1\tcontig2\t%s_links\t%s_links\n' "$aligner_a" "$aligner_b"
        # Join on the contig pair (two columns) by gluing them into one key.
        join -t $'\t' -a 1 -a 2 -e 0 -o 0,1.2,2.2 \
                <(awk 'BEGIN { OFS = "\t" } { print $1 "|" $2, $3 }' "$work_dir/${hap}.a.links") \
                <(awk 'BEGIN { OFS = "\t" } { print $1 "|" $2, $3 }' "$work_dir/${hap}.b.links") \
            | awk -F'\t' 'BEGIN { OFS = "\t" } { split($1, k, "|"); print k[1], k[2], $2, $3 }'
    } > "$links"
    rm -f "$work_dir/${hap}.a.links" "$work_dir/${hap}.b.links"

    awk -F'\t' -v A="$aligner_a" -v B="$aligner_b" '
        NR == 1 { next }
        {
            a = $3; b = $4
            if ($1 == $2) { intra_a += a; intra_b += b; next }
            n++; sa += a; sb += b; saa += a * a; sbb += b * b; sab += a * b
            mn += (a < b) ? a : b; mx += (a > b) ? a : b
            if (a > 0 && b > 0) both++
            else if (a > 0) only_a++
            else only_b++
        }
        END {
            r = "NA"
            den = sqrt(n * saa - sa * sa) * sqrt(n * sbb - sb * sb)
            if (n > 1 && den > 0) r = sprintf("%.5f", (n * sab - sa * sb) / den)
            print "metric\tvalue"
            print "intra_contig_pairs_" A "\t" intra_a + 0
            print "intra_contig_pairs_" B "\t" intra_b + 0
            print "inter_contig_pairs_" A "\t" sa + 0
            print "inter_contig_pairs_" B "\t" sb + 0
            print "contig_pairs_linked_by_both\t" both + 0
            print "contig_pairs_linked_only_by_" A "\t" only_a + 0
            print "contig_pairs_linked_only_by_" B "\t" only_b + 0
            print "pearson_r_inter_contig_link_counts\t" r
            printf "weighted_jaccard_inter_contig_links\t%s\n", (mx > 0) ? sprintf("%.5f", mn / mx) : "NA"
        }' "$links" > "${prefix}.contig_link_summary.tsv"

    # Contig pairs whose link counts differ most between aligners.
    {
        printf 'contig1\tcontig2\t%s_links\t%s_links\tdifference\n' "$aligner_a" "$aligner_b"
        awk -F'\t' 'NR > 1 && $1 != $2 { d = $4 - $3; print $0 "\t" d "\t" (d < 0 ? -d : d) }' "$links" \
            | sort -t $'\t' -k6,6nr | awk 'NR <= 50' | cut -f1-5   # not head: it would kill sort (SIGPIPE) under pipefail
    } > "${prefix}.contig_links.top_differences.tsv"

    echo "Wrote $links"
    echo "Wrote ${prefix}.contig_link_summary.tsv"
    echo "Wrote ${prefix}.contig_links.top_differences.tsv"

    echo "=== $hap read concordance ==="
    cat "${prefix}.read_concordance.tsv"
    echo "=== $hap contig links ==="
    cat "${prefix}.contig_link_summary.tsv"
done

echo "=== speed and memory ==="
cat "$ratio_out"

# Local scratch is wiped automatically; clean up the fallback work directory.
[[ $work_dir == /lscratch/* ]] || rm -rf "$work_dir"
