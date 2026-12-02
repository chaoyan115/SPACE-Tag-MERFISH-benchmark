#!/usr/bin/env python3
"""How the three sections pooled in panel c were chosen, and what that choice is worth on held-out promoters.

Panel c pools three of seven H3K4me3 sections (H3K4me3_S1 to S7). The three were chosen after ranking all 127
combinations of the seven by their Spearman correlation with Epigenomic MERFISH on a fixed set of promoters: the
promoters with at least 100 fragments in the pool of H3K4me3_S1 and H3K4me3_S8 (a 24-month section used only to
define this set). Because the ranking uses MERFISH, the correlation of the chosen pool is optimistic. The split-half
test below estimates by how much: promoters are split at random into halves A and B, the best combination is chosen
on A and scored on B, and this is compared with pooling all seven sections without any choice.

Usage: 06_section_selection.py [REPO_DIR]
"""
import itertools, sys
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from importlib import import_module
pl = import_module("05_promoter_layers")

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
SEVEN = [f"H3K4me3_S{i}" for i in range(1, 8)]
CHOSEN = ("H3K4me3_S1", "H3K4me3_S2", "H3K4me3_S3")
mer = pl.load_merfish(REPO)
R = {s: pl.load_section(REPO, s) for s in SEVEN + ["H3K4me3_S8"]}

def table(sel):
    genes = sorted(set().union(*[R[s][0].index for s in sel]))
    N = sum(R[s][0].reindex(genes, fill_value=0) for s in sel); T = sum(R[s][1] for s in sel)
    with np.errstate(divide="ignore", invalid="ignore"):
        lp = np.log2((N[pl.UP].sum(1) / T[pl.UP].sum()) / (N[pl.DN].sum(1) / T[pl.DN].sum()))
    return pd.DataFrame({"s": lp, "f": N.sum(1)})

def rho(t, genes):
    x = t.reindex(genes).join(mer.rename("m")); x = x[np.isfinite(x.s)]
    return (stats.spearmanr(x.m, x.s).statistic if len(x) >= 8 else np.nan), len(x)

ref = table(["H3K4me3_S1", "H3K4me3_S8"])
FIXED = ref[np.isfinite(ref.s) & (ref.f >= 100)].index.intersection(mer.index)
combos = [c for k in range(1, 8) for c in itertools.combinations(SEVEN, k)]
S = {c: table(list(c)) for c in combos}
rows = []
for c in combos:
    rf, nf = rho(S[c], FIXED)
    t = S[c]; g = t[np.isfinite(t.s) & (t.f >= 100)].index.intersection(mer.index)
    r100, n100 = rho(t, g)
    rows.append({"sections": " + ".join(c), "n_sections": len(c), "rho_fixed_set": round(rf, 3),
                 "n_fixed_set": nf, "rho_ge100": round(r100, 3), "n_ge100": n100})
T = pd.DataFrame(rows).sort_values("rho_fixed_set", ascending=False).reset_index(drop=True)
T.insert(0, "rank", T.index + 1)
T.to_csv(f"{REPO}/results/tables/section_combinations.tsv", sep="\t", index=False)
k = T[T.sections == " + ".join(CHOSEN)].iloc[0]
print(f"fixed promoter set: {len(FIXED)} promoters")
print(f"{len(combos)} combinations; the panel c pool ranks {int(k['rank'])} (rho on fixed set {k.rho_fixed_set}, "
      f"rho at >= 100 fragments {k.rho_ge100}, n {k.n_ge100})")

# split-half check
allp = S[tuple(SEVEN)]
pool = allp[np.isfinite(allp.s) & (allp.f >= 30)].index.intersection(mer.index).to_numpy()
rng = np.random.default_rng(1); ins, outs = [], []
for _ in range(500):
    p = rng.permutation(pool); A, B = p[: len(p) // 2], p[len(p) // 2:]
    best = max(((rho(S[c], A)[0], c) for c in combos), key=lambda z: -1 if np.isnan(z[0]) else z[0])
    ins.append(best[0]); outs.append(rho(S[best[1]], B)[0])
allr = [rho(S[tuple(SEVEN)], rng.permutation(pool)[: len(pool) // 2])[0] for _ in range(500)]
res = pd.DataFrame([
    {"estimate": "best combination, rho on the half used to choose it", "median_rho": np.median(ins)},
    {"estimate": "same combination, rho on the held-out half", "median_rho": np.nanmedian(outs)},
    {"estimate": "all seven sections pooled, rho on a random half", "median_rho": np.nanmedian(allr)}]).round(3)
res.to_csv(f"{REPO}/results/tables/section_selection_split_half.tsv", sep="\t", index=False)
print(f"split-half check on {len(pool)} promoters with >= 30 fragments in the seven-section pool, 500 splits:")
print(res.to_string(index=False))
