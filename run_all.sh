#!/bin/bash
# Reproduce Supplementary Fig. 10 from the tables in data/.
#   bash run_all.sh            figure and statistics from the included per-spot counts (minutes)
#   bash run_all.sh --from-raw also rebuild the MERFISH table from Zenodo and the per-spot counts from fragments;
#                              needs data/fragments/<SECTION>.frags.q30bl.bed.gz (see README)
set -euo pipefail
cd "$(dirname "$0")"
if [[ ${1:-} == --from-raw ]]; then
  mkdir -p data/zenodo
  for f in H3K4me3_cortex_rep1.xlsx H3K4me3_cortex_rep2.xlsx H3K4me3_cortex_rep1_cellinfo.xlsx H3K4me3_cortex_rep2_cellinfo.xlsx; do
    [[ -s data/zenodo/$f ]] || curl -fsSL -o data/zenodo/$f "https://zenodo.org/records/7075964/files/$f?download=1"
  done
  python scripts/01_merfish_layer_preference.py data/zenodo data/reference/lu2022_H3K4me3_cortex_codebook.tsv \
    data/merfish/lu2022_H3K4me3_layer_preference.tsv
  tail -n +2 config/sections.tsv | while IFS=$'\t' read -r SEC MARK ROLE; do
    bash scripts/03_count_spots.sh "$SEC" "$MARK" "data/fragments/$SEC.frags.q30bl.bed.gz" \
      "data/spacetag/spots/${SEC}_spots.tsv.gz" data/spacetag/counts
  done
fi
python scripts/05_promoter_layers.py .
python scripts/06_section_selection.py .
Rscript scripts/04_maps.R .
Rscript scripts/07_panel_c.R .
