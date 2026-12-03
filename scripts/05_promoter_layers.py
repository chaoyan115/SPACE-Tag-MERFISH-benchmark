#!/usr/bin/env python3
"""Panel c: cortical layer preference of H3K4me3 at individual promoters, SPACE-Tag versus Epigenomic MERFISH.

For each section, spots in isocortical layers 2/3 and 4 (upper) and layers 5 and 6 (deep; 6a and 6b combined,
layer 1 excluded) are taken from the Allen CCFv3 registration. Promoter fragments and total fragments are summed
over the upper and the deep spots of the pooled sections (by default the six sections H3K4me3_S2 to H3K4me3_S7).
Layer preference = log2 of the upper rate over the deep
rate, where rate = promoter fragments / total fragments of the layer group. Agreement with MERFISH is the Spearman
correlation over promoters with at least MIN_FRAGS pooled fragments in layers 2/3 to 6.

Usage: 05_promoter_layers.py [REPO_DIR] [--sections S1,S2,...] [--min-frags 100] [--merfish TABLE --tag NAME]
"""
import argparse, os, re
import numpy as np
import pandas as pd
from scipy import stats

LAY = ["2/3", "4", "5", "6"]
UP, DN = ["2/3", "4"], ["5", "6"]


def layer_of(region, acronym):
    if region != "Isocortex":
        return ""
    m = re.search(r"(2/3|6a|6b|1|4|5)$", str(acronym))
    return {"6a": "6", "6b": "6"}.get(m.group(1), m.group(1)) if m else ""


def load_section(repo, sec):
    """Promoter x layer fragment counts and layer total fragments for one section."""
    sp = pd.read_csv(f"{repo}/data/spacetag/spots/{sec}_spots.tsv.gz", sep="\t")
    ct = pd.read_csv(f"{repo}/data/spacetag/counts/{sec}_spot_counts.tsv.gz", sep="\t")
    pc = pd.read_csv(f"{repo}/data/spacetag/counts/{sec}_promoter_counts.tsv.gz", sep="\t")
    sp["L"] = [layer_of(r, a) for r, a in zip(sp.region, sp.acronym)]
    d = sp[sp.L.isin(LAY)].merge(ct, on="barcode")
    d = d[d.total_frags > 0]
    N = pc.merge(d[["barcode", "L"]], on="barcode").groupby(["gene", "L"]).frags.sum() \
          .unstack(fill_value=0).reindex(columns=LAY, fill_value=0)
    T = d.groupby("L").total_frags.sum().reindex(LAY)
    return N, T


def pooled(R, sel, merfish):
    """Per-promoter MERFISH and SPACE-Tag layer preference for a pool of sections (finite values only)."""
    genes = sorted(set().union(*[R[s][0].index for s in sel]))
    N = sum(R[s][0].reindex(genes, fill_value=0) for s in sel)
    T = sum(R[s][1] for s in sel)
    with np.errstate(divide="ignore", invalid="ignore"):
        lp = np.log2((N[UP].sum(1) / T[UP].sum()) / (N[DN].sum(1) / T[DN].sum()))
    x = pd.DataFrame({"merfish": merfish}).join(pd.DataFrame({"spacetag": lp, "frags": N.sum(1)}), how="inner")
    return x[np.isfinite(x.spacetag)]


def load_merfish(repo, path=None):
    m = pd.read_csv(path or f"{repo}/data/merfish/lu2022_H3K4me3_layer_preference.tsv", sep="\t")
    return m.set_index("gene").log2_upper_vs_deep


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("repo", nargs="?", default=".")
    ap.add_argument("--sections", default="H3K4me3_S2,H3K4me3_S3,H3K4me3_S4,H3K4me3_S5,H3K4me3_S6,H3K4me3_S7")
    ap.add_argument("--min-frags", type=int, default=100)
    ap.add_argument("--merfish", default=None, help="MERFISH table (default data/merfish/lu2022_H3K4me3_layer_preference.tsv)")
    ap.add_argument("--tag", default="panel_c", help="prefix of the output tables")
    a = ap.parse_args()
    sel = a.sections.split(",")
    mer = load_merfish(a.repo, a.merfish)
    R = {s: load_section(a.repo, s) for s in sel}
    for s in sel:
        print(f"{s}: layer total fragments {R[s][1].to_dict()}")
    x = pooled(R, sel, mer)
    sub = x[x.frags >= a.min_frags]
    r = stats.spearmanr(sub.merfish, sub.spacetag)
    os.makedirs(f"{a.repo}/results/tables", exist_ok=True)
    x.to_csv(f"{a.repo}/results/tables/{a.tag}_promoter_values.tsv", sep="\t", index_label="gene", float_format="%.6g")
    pd.DataFrame([{"sections": " + ".join(sel), "min_frags": a.min_frags, "n_promoters": len(sub),
                   "spearman_rho": round(r.statistic, 4), "p_value": f"{r.pvalue:.2g}"}]) \
      .to_csv(f"{a.repo}/results/tables/{a.tag}_spearman.tsv", sep="\t", index=False)
    print(f"{len(x)} of {len(mer)} promoters have fragments in both layer groups")
    print(f"promoters with >= {a.min_frags} fragments: n = {len(sub)}, Spearman rho = {r.statistic:.3f}, P = {r.pvalue:.2g}")
