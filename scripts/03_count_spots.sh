#!/bin/bash
# Per-spot fragment counts for one SPACE-Tag section, restricted to its in-tissue spots.
#   <SECTION>_spot_counts.tsv.gz      barcode, total_frags, locus_frags  (every in-tissue spot, zeros included)
#   <SECTION>_promoter_counts.tsv.gz  barcode, gene, frags               (H3K4me3 only, non-zero rows)
# Locus set: H3K27ac = the 139 enhancers extended by 1 kb on each side and merged; H3K4me3 = the 127 promoters
# at their reported coordinates. A fragment is counted once per locus set and once per promoter, however many
# loci it overlaps.
#
# Usage: 03_count_spots.sh SECTION MARK FRAGS.bed.gz SPOTS.tsv.gz OUT_DIR [REF_DIR]
set -euo pipefail
export LC_ALL=C   # sort and join must use the same collation
SEC=$1; MARK=$2; FR=$3; SPOTS=$4; OUT=$5
REF=${6:-$(cd "$(dirname "$0")/../data/reference" && pwd)}
for f in "$FR" "$SPOTS"; do [[ -s $f ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done
command -v bedtools >/dev/null || { echo "ERROR: bedtools not on PATH" >&2; exit 1; }
mkdir -p "$OUT"; TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

case $MARK in
  H3K27ac) awk 'BEGIN{OFS="\t"}{s=$2-1000; if(s<0)s=0; print $1,s,$3+1000}' "$REF/lu2022_H3K27ac_cortex_enhancers.bed" \
             | sort -k1,1 -k2,2n | bedtools merge -i - | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"set"}' > "$TMP/set.bed" ;;
  H3K4me3) sort -k1,1 -k2,2n "$REF/lu2022_H3K4me3_cortex_promoters.bed" > "$TMP/prom.bed"
           awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"set"}' "$TMP/prom.bed" > "$TMP/set.bed" ;;
  *) echo "ERROR: MARK must be H3K27ac or H3K4me3" >&2; exit 1 ;;
esac
zcat "$SPOTS" | awk -F'\t' 'NR>1{print $1}' | sort -u > "$TMP/bcs"

# total fragments per in-tissue spot
zcat "$FR" | awk -F'\t' 'NR==FNR{k[$1]; next} {b=$4; sub(/-1$/,"",b); if(b in k) c[b]++} END{for(b in c) print b"\t"c[b]}' \
  "$TMP/bcs" - | sort -k1,1 > "$TMP/tot"

# fragments per spot in a locus file; a fragment overlapping several loci with the same name counts once
count_by_name() {   # $1 = loci bed with name in column 4
  bedtools intersect -a "$FR" -b "$1" -wa -wb \
    | awk -F'\t' 'NR==FNR{k[$1]; next}
                 {b=$4; sub(/-1$/,"",b); if(!(b in k)) next
                  id=$1":"$2":"$3":"$4; if(id!=prev){delete seen; prev=id} if(!seen[$9]++) c[b"\t"$9]++}
                 END{for(x in c) print x"\t"c[x]}' "$TMP/bcs" -
}
count_by_name "$TMP/set.bed" | cut -f1,3 | sort -k1,1 > "$TMP/set"

join -t$'\t' -a1 -e0 -o 0,2.2 "$TMP/bcs" "$TMP/tot" | join -t$'\t' -a1 -e0 -o 0,1.2,2.2 - "$TMP/set" \
  | awk 'BEGIN{print "barcode\ttotal_frags\tlocus_frags"}{print}' | gzip -n > "$OUT/${SEC}_spot_counts.tsv.gz"

if [[ $MARK == H3K4me3 ]]; then
  count_by_name "$TMP/prom.bed" | sort -k1,1 -k2,2 \
    | awk 'BEGIN{print "barcode\tgene\tfrags"}{print}' | gzip -n > "$OUT/${SEC}_promoter_counts.tsv.gz"
fi
echo "$SEC: $(wc -l < "$TMP/bcs") in-tissue spots, $(awk '{s+=$2}END{print s}' "$TMP/tot") fragments, $(awk '{s+=$2}END{print s+0}' "$TMP/set") in the locus set"
