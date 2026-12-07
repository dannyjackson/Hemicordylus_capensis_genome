#!/bin/bash
#SBATCH --job-name=pretext_tracks
#SBATCH --cpus-per-task=2
#SBATCH --mem=8g
#SBATCH --time=2:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --output=%x_%j.out

if [ $# -lt 2 ]; then
    echo "Adds YaHS contig-edge tracks to a Pretext map made by 4a_pretext_map.sh."
    echo ""
    echo "Usage: sbatch 4b_pretext_tracks.sh PRETEXT AGP[:SUFFIX] [AGP[:SUFFIX] ...]"
    echo "  PRETEXT  a .pretext map from 4a_pretext_map.sh (left unchanged)"
    echo "  AGP      a YaHS <hap>_scaffolds_final.agp"
    echo "  SUFFIX   optional text appended to scaffold names so they match the map,"
    echo "           e.g. _hap1 for the dual map (see 4_curation.md step 2)"
    echo ""
    echo "Output, next to PRETEXT:"
    echo "  <name>.tracks.pretext    copy of the map with two graph tracks:"
    echo "    contigs  alternates 1/2 for each contig piece, so every contig edge is a step"
    echo "    joins    1 around each YaHS gap (join), padded by JOIN_PAD bp on each side"
    echo "  <name>.contigs.bedgraph, <name>.joins.bedgraph"
    echo ""
    echo "Set JOIN_PAD to change the padding (default 25000), e.g. JOIN_PAD=10000 sbatch ..."
    exit 1
fi

source myconda
mamba activate hic_env
set -eo pipefail

PRETEXT=$1
shift
JOIN_PAD=${JOIN_PAD:-25000}
OUT=$(dirname ${PRETEXT})
NAME=$(basename ${PRETEXT} .pretext)

CONTIGS=${OUT}/${NAME}.contigs.bedgraph
JOINS=${OUT}/${NAME}.joins.bedgraph
: > ${CONTIGS}
: > ${JOINS}

for entry in "$@"; do
    AGP=${entry%%:*}
    SUFFIX=""
    if [[ ${entry} == *:* ]]; then SUFFIX=${entry#*:}; fi

    # AGP columns: scaffold, start, end, part, type (W = contig piece, N/U = gap), ...
    # bedGraph is 0-based, so start - 1.
    awk -v sfx="${SUFFIX}" 'BEGIN{OFS="\t"} $1 !~ /^#/ && $5 == "W" {
        name = $1 sfx
        if (name != last) { last = name; v = 1 } else { v = (v == 1 ? 2 : 1) }
        print name, $2 - 1, $3, v
    }' ${AGP} >> ${CONTIGS}

    # Gaps are tiny next to one map pixel, so pad them to stay visible.
    awk -v sfx="${SUFFIX}" -v pad=${JOIN_PAD} 'BEGIN{OFS="\t"} $1 !~ /^#/ && ($5 == "N" || $5 == "U") {
        s = $2 - 1 - pad; if (s < 0) s = 0
        print $1 sfx, s, $3 + pad, 1
    }' ${AGP} >> ${JOINS}
done

echo "contig pieces: $(wc -l < ${CONTIGS})   joins: $(wc -l < ${JOINS})"

# Inject into a copy so the original map is not changed.
cp ${PRETEXT} ${OUT}/${NAME}.tracks.pretext
PretextGraph -i ${OUT}/${NAME}.tracks.pretext -n "contigs" < ${CONTIGS}
PretextGraph -i ${OUT}/${NAME}.tracks.pretext -n "joins"   < ${JOINS}
