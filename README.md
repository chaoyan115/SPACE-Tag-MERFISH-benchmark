# SPACE-Tag benchmark against Epigenomic MERFISH

Code and processed data to reproduce Supplementary Fig. 10 of the SPACE-Tag paper: SPACE-Tag H3K27ac and H3K4me3
profiles of coronal mouse brain sections compared at the loci imaged by Epigenomic MERFISH in adult mouse
somatosensory cortex (Lu et al. 2022).

| Panel | What it shows | Script |
|---|---|---|
| a | H3K27ac_S1: H3K27ac at the 139 MERFISH enhancers (±1 kb), with manual anatomical annotation | `scripts/04_maps.R` |
| b | H3K4me3_S1: H3K4me3 at the 127 MERFISH promoters, with Allen CCFv3 registration | `scripts/04_maps.R` |
| c | Per-promoter cortical layer preference of H3K4me3, SPACE-Tag (six pooled sections, H3K4me3_S2 to H3K4me3_S7) versus MERFISH | `scripts/05_promoter_layers.py`, `scripts/07_panel_c.R` |

Expected result for panel c: Spearman ρ = 0.62 for the 92 promoters with at least 100 SPACE-Tag fragments
(P = 4.1 × 10⁻¹¹). Without a fragment cutoff, ρ = 0.50 for all 124 promoters with fragments in both layer groups.

## Quick start

```bash
conda env create -f environment.yml
conda activate spacetag-merfish-benchmark
bash run_all.sh
```

This uses the per-spot counts in `data/spacetag/counts/` and writes the figures to `results/figures/` and the
statistics to `results/tables/`. It runs in a few minutes on a laptop.

`notebooks/suppfig10_epimerfish.ipynb` runs the same steps and ends with a cell that checks every number printed in
the figure (ρ, n and colour limits). The final multi-panel layout was assembled by hand
and is not reproduced; the notebook redraws the data content of each panel.

To rebuild everything from the primary data, place one fragment file per section at
`data/fragments/<SECTION>.frags.q30bl.bed.gz` (made with `scripts/02_filter_fragments.sh` from the deduplicated BAM
files deposited with the paper) and run `bash run_all.sh --from-raw`. This also downloads the MERFISH data from
Zenodo.

## Inputs

**Epigenomic MERFISH (Lu et al. 2022).** Locus coordinates are those of the published H3K27ac and H3K4me3 cortex
codebooks (Lu et al. 2022, Table S2):

- `data/reference/lu2022_H3K27ac_cortex_enhancers.bed`: 139 putative enhancers.
- `data/reference/lu2022_H3K4me3_cortex_promoters.bed` and `lu2022_H3K4me3_cortex_codebook.tsv`: 127 promoters;
  the codebook gives the barcode ID used in the Zenodo files.

Decoded loci and layer assignments of single cells (P56, two replicate sections) come from Zenodo record
[7075964](https://zenodo.org/records/7075964) (CC BY 4.0). `scripts/01_merfish_layer_preference.py` turns them
into `data/merfish/lu2022_H3K4me3_layer_preference.tsv`.

**Anatomy palette.** Region colours, labels and legend order come from `data/common/anatomy_palette.json`
(md5 `0b67c257780917b35e4705bf6e349e5c`). The same file is used by
[SPACE-Tag-HD-Brain_typing](https://github.com/chaoyan115/SPACE-Tag-HD-Brain_typing) so that both figures draw
brain regions identically. Regions follow the Allen CCFv3 coarse structures; the manual annotation of H3K27ac_S1
adds an amygdala class.

**SPACE-Tag.** Regular Visium sections (55 µm spots, 100 µm centre to centre), aligned to the full mm10 genome.
For each section, `data/spacetag/spots/<SECTION>_spots.tsv.gz` lists every in-tissue spot with its array
position and anatomical label (`region`, `acronym`). `data/spacetag/counts/` holds the fragment counts per spot
made by `scripts/03_count_spots.sh`.

| Section | Mark | Anatomy | Used for |
|---|---|---|---|
| H3K27ac_S1 | H3K27ac | manual annotation | panel a |
| H3K4me3_S1 | H3K4me3 | Allen CCFv3 (ABBA) | panel b |
| H3K4me3_S2 to H3K4me3_S7 | H3K4me3 | Allen CCFv3 (ABBA) | panel c |
| H3K4me3_S8 | H3K4me3 | Allen CCFv3 (ABBA) | not used |

The ENCODE mm10 blacklist v2 (Amemiya et al. 2019) is needed only for step 02:
<https://github.com/Boyle-Lab/Blacklist/raw/master/lists/mm10-blacklist.v2.bed.gz>.

## Methods

**Fragments.** Reads with mapping quality below 30 or overlapping the ENCODE mm10 blacklist v2 are removed
(`02_filter_fragments.sh`).

**Counting.** Fragments of the in-tissue spots are counted per spot with bedtools (`03_count_spots.sh`). The
H3K27ac enhancers are extended by 1 kb on each side and merged. The promoters are used at their reported
coordinates. A fragment is counted once per locus set, and once per promoter for the per-promoter counts.

**Maps (panels a and b).** Locus-set and total fragment counts are each smoothed with a Gaussian kernel
(σ = 250 µm), and their ratio is shown as log2 fold change over the section mean. The isocortex is outlined by the
0.5 contour of the isocortex indicator smoothed with σ = 60 µm on a 25 µm grid. Spot positions are
x = column × 50 µm and y = row × 86.6 µm. The colour limits are those of the published figure.

**MERFISH layer preference.** With the two replicates pooled, the decoded spots of each promoter are summed over
the cells of layers II/III and IV and over the cells of layers V and VI. A pseudocount of 1 is added to each sum,
and each sum is divided by the number of cells in its layer group. The layer preference is the log2 ratio of the
upper to the deep rate. This is the table used for the published figure. `--metric positive_cells` instead scores a
cell as positive if at least one spot of the promoter was decoded in it, as in the original study, and uses the
fraction of positive cells. With that table, panel c gives ρ = 0.63 (n = 92).

**SPACE-Tag layer preference (panel c).** The six H3K4me3 sections H3K4me3_S2 to H3K4me3_S7 are pooled. Isocortical spots are assigned to layers from the CCFv3 registration,
with layers 6a and 6b combined and layer 1 excluded. H3K4me3 promoter fragments are summed over the spots in
layers 2/3 and 4 and over the spots in layers 5 and 6 of the six pooled sections (H3K4me3_S2 to H3K4me3_S7), and each sum is divided by the
total fragments of its layer group. The layer preference is the log2 ratio of the upper to the deep rate.
124 of the 127 promoters have fragments in both layer groups. Agreement with MERFISH is the Spearman
correlation over the promoters with at least 100 fragments.

## Repository layout

```
config/sections.tsv          section names, marks and roles
data/common/                 anatomy palette shared with SPACE-Tag-HD-Brain_typing
data/reference/              MERFISH loci (Lu et al. 2022, Table S2)
data/merfish/                MERFISH layer preference per promoter (step 01)
data/spacetag/spots/         in-tissue spots with array position and anatomy
data/spacetag/counts/        fragment counts per spot (step 03)
scripts/01-05, 07            analysis steps, in run order
notebooks/                   one notebook that reruns the figure and checks its numbers
results/                     figures and tables written by run_all.sh
```

## Software

Python 3 (pandas 2.3.3, NumPy 2.2.6, SciPy 1.15.3, openpyxl 3.1.5, pysam 0.23.3), bedtools 2.31.1 and
R 4.4.3 (data.table 1.17.8, jsonlite 2.0.0, ggplot2 4.0.2, ggrastr 1.0.2, ggrepel 0.9.8, patchwork 1.3.2). See `environment.yml`.

## References

- Lu, T., Ang, C. E. & Zhuang, X. Spatially resolved epigenomic profiling of single cells in complex tissues.
  *Cell* **185**, 4448–4464 (2022). https://doi.org/10.1016/j.cell.2022.09.035
- Amemiya, H. M., Kundaje, A. & Boyle, A. P. The ENCODE Blacklist: identification of problematic regions of the
  genome. *Sci. Rep.* **9**, 9354 (2019). https://doi.org/10.1038/s41598-019-45839-z
- Quinlan, A. R. & Hall, I. M. BEDTools: a flexible suite of utilities for comparing genomic features.
  *Bioinformatics* **26**, 841–842 (2010). https://doi.org/10.1093/bioinformatics/btq033

## License

Code: MIT (see `LICENSE`). The MERFISH-derived files in `data/reference/` and `data/merfish/` are derived from
Lu et al. 2022 and Zenodo record 7075964 (CC BY 4.0); please cite the original study when using them.
