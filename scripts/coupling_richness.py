"""Coupling within matched richness bands (richness = # of the 416 ARG families detected in the run)."""
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from scipy.spatial.distance import pdist
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
W = pd.read_parquet(f"{D}/processed/genus_matrix.parquet")
c = G.index.intersection(W.index); G, M, W = G.loc[c], M.loc[c], W.loc[c]
R = (G.values > 0).sum(1); A = G.values.astype(float); Wv = W.values.astype(float)
ok = (A.sum(1) > 0) & (Wv.sum(1) > 0); A = A / np.maximum(A.sum(1, keepdims=True), 1e-12)
y = M.env.values; grp = M.project_accession.values
bands = [(3, 9), (10, 24), (25, 49), (50, 999)]
rng = np.random.default_rng(0)
def balanced(ii, per=15, cap=300):
    out = np.concatenate([rng.choice(ii[grp[ii] == p], min(per, (grp[ii] == p).sum()), replace=False) for p in np.unique(grp[ii])])
    return rng.choice(out, min(cap, len(out)), replace=False)
res = {}
for e in np.unique(y):
    res[e] = {}
    for lo, hi in bands:
        ii = np.where((y == e) & ok & (R >= lo) & (R <= hi))[0]
        if len(ii) < 60 or len(np.unique(grp[ii])) < 5: res[e][f"{lo}-{hi}"] = None; continue
        v = [spearmanr(pdist(A[s], "braycurtis"), pdist(Wv[s], "braycurtis"))[0] for s in (balanced(ii) for _ in range(20))]
        res[e][f"{lo}-{hi}"] = [round(float(np.mean(v)), 3), *np.percentile(v, [2.5, 97.5]).round(3).tolist(), int(len(ii)), int(len(np.unique(grp[ii])))]
    print(e, res[e], flush=True)
json.dump(res, open("results/coupling_richness.json", "w"), indent=1)
