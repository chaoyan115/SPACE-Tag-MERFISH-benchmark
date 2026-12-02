#!/usr/bin/env python3
"""Cortical layer preference of each H3K4me3 promoter in Epigenomic MERFISH (Lu et al. 2022).

Input: the four H3K4me3 cortex files from Zenodo record 7075964 (two replicate sections, P56 somatosensory cortex):
  H3K4me3_cortex_rep{1,2}.xlsx           decoded spots: Barcode ID, Cell ID
  H3K4me3_cortex_rep{1,2}_cellinfo.xlsx  cells: Cell ID, Layer ID (II/III, IV, V, VI)
Barcode ID n is the nth locus of the H3K4me3 cortex codebook (Lu et al. 2022, Table S2); IDs above 127 are not
promoters and are ignored. Replicates are pooled.

--metric detections (default; used for the published figure)
    upper rate = (decoded spots of the promoter in layer II/III and IV cells + 1) / number of those cells
    deep rate  = (decoded spots in layer V and VI cells + 1) / number of those cells
--metric positive_cells
    a cell is positive if at least one spot of the promoter was decoded in it (the scoring of the original study);
    upper and deep rates are fractions of positive cells, without pseudocount.
Layer preference = log2(upper rate / deep rate).

Usage: 01_merfish_layer_preference.py ZENODO_DIR CODEBOOK.tsv OUT.tsv [--metric detections|positive_cells]
"""
import argparse
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("zenodo_dir"); ap.add_argument("codebook"); ap.add_argument("out")
ap.add_argument("--metric", choices=["detections", "positive_cells"], default="detections")
a = ap.parse_args()
LAYERS = ["II/III", "IV", "V", "VI"]
UPPER, DEEP = ["II/III", "IV"], ["V", "VI"]

cb = pd.read_csv(a.codebook, sep="\t")
cells, spots = [], []
for rep in ("rep1", "rep2"):
    c = pd.read_excel(f"{a.zenodo_dir}/H3K4me3_cortex_{rep}_cellinfo.xlsx")
    s = pd.read_excel(f"{a.zenodo_dir}/H3K4me3_cortex_{rep}.xlsx")
    c = c.rename(columns={"Cell ID": "cell", "Layer ID": "layer"})[["cell", "layer"]]
    c = c[c.layer.isin(LAYERS)].assign(rep=rep)
    s = s.rename(columns={"Barcode ID": "locus_idx", "Cell ID": "cell"})[["locus_idx", "cell"]]
    s = s[s.locus_idx.isin(cb.locus_idx)].assign(rep=rep)
    cells.append(c)
    spots.append(s.merge(c, on=["rep", "cell"]))          # spots in layer-assigned cells
cells, spots = pd.concat(cells), pd.concat(spots)
if a.metric == "positive_cells":
    spots = spots.drop_duplicates(["rep", "cell", "locus_idx"])
pc = 1 if a.metric == "detections" else 0

n_cells = cells.layer.value_counts().reindex(LAYERS)
n = spots.groupby(["locus_idx", "layer"]).size().unstack(fill_value=0).reindex(index=cb.locus_idx, columns=LAYERS, fill_value=0)
rate = n / n_cells
up = (n[UPPER].sum(1) + pc) / n_cells[UPPER].sum()
dp = (n[DEEP].sum(1) + pc) / n_cells[DEEP].sum()
with np.errstate(divide="ignore"):
    lp = np.log2(up / dp)

res = cb.set_index("locus_idx").assign(
    count=n.sum(1),
    rate_L2_3=rate["II/III"].round(4), rate_L4=rate["IV"].round(4), rate_L5=rate["V"].round(4), rate_L6=rate["VI"].round(4),
    log2_upper_vs_deep=lp.round(3))
res = res.rename(columns={"count": "decoded_spots" if a.metric == "detections" else "positive_cells"})
res.reset_index().to_csv(a.out, sep="\t", index=False)
print(f"metric {a.metric}; cells per layer (both replicates): {n_cells.to_dict()}")
print(f"wrote {a.out}: {len(res)} promoters, {int(np.isfinite(res.log2_upper_vs_deep).sum())} with a finite layer preference")
