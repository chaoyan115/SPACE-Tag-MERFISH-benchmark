#!/bin/bash
# Analysis fragments for one SPACE-Tag section: deduplicated BAM (full mm10) -> reads with MAPQ >= 30,
# minus the ENCODE mm10 blacklist v2. One record per read: chrom, start, end, spot barcode (CB tag), 1.
# The end coordinate is reference_end + 1, the record format of the SPACE-Tag processing pipeline.
#
# Usage: 02_filter_fragments.sh DEDUP.bam mm10-blacklist.v2.bed OUT_PREFIX
# Output: OUT_PREFIX.frags.q30bl.bed.gz (+ .tbi)
set -euo pipefail
BAM=$1; BL=$2; OUT=$3
for f in "$BAM" "$BL"; do [[ -s $f ]] || { echo "ERROR: missing $f" >&2; exit 1; }; done
for t in python bedtools bgzip tabix; do command -v $t >/dev/null || { echo "ERROR: $t not on PATH" >&2; exit 1; }; done
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

python - "$BAM" "$TMP/q30.bed" <<'PY'
import sys, pysam
n = k = 0
with pysam.AlignmentFile(sys.argv[1], "rb") as b, open(sys.argv[2], "w") as o:
    for r in b.fetch():
        if r.mapping_quality == 0:
            continue
        n += 1
        if r.mapping_quality < 30:
            continue
        k += 1
        o.write(f"{r.reference_name}\t{r.reference_start}\t{r.reference_end + 1}\t{r.get_tag('CB')}\t1\n")
print(f"reads MAPQ >= 1: {n}; MAPQ >= 30: {k}", file=sys.stderr)
PY
bedtools intersect -v -a "$TMP/q30.bed" -b "$BL" | sort -k1,1 -k2,2n -T "$TMP" > "$OUT.frags.q30bl.bed"
echo "after blacklist: $(wc -l < "$OUT.frags.q30bl.bed")"
bgzip -f "$OUT.frags.q30bl.bed" && tabix -f -p bed "$OUT.frags.q30bl.bed.gz"
