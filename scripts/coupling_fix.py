import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from scipy.spatial.distance import pdist
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
W = pd.read_parquet(f"{D}/processed/genus_matrix.parquet")
c = G.index.intersection(W.index); G, M, W = G.loc[c], M.loc[c], W.loc[c]
y = M.env.values; rng = np.random.default_rng(0); cp = {}
for e in np.unique(y):
    ii = np.where(y == e)[0]
    ok = (G.values[ii].sum(1) > 0) & (W.values[ii].sum(1) > 0)
    n_bad = int((~ok).sum()); ii = ii[ok]
    if len(ii) < 60: continue
    ii = rng.choice(ii, min(400, len(ii)), replace=False)
    A = G.values[ii]; A = A / A.sum(1, keepdims=True)
    r = spearmanr(pdist(A, "braycurtis"), pdist(W.values[ii], "braycurtis"))[0]
    cp[e] = {"n": int(len(ii)), "dropped_empty_runs": n_bad, "spearman": round(float(r), 3)}
json.dump(cp, open("results/resistome_taxonomy_coupling.json", "w"), indent=1); print(json.dumps(cp, indent=1))
