"""Follow-up to permanova.py: (1) adjusted R2 (year as categories vs linear), (2) dispersion test (betadisper-style).
Same sampling as permanova.py (<=8 runs/project, <=300/env, seed 0)."""
import sys, json, numpy as np, pandas as pd
from scipy.spatial.distance import pdist, squareform
from scipy.stats import f_oneway
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
W = pd.read_parquet(f"{D}/processed/genus_matrix.parquet"); q = pd.read_parquet(f"{D}/processed/runs_qc_cov.parquet")
c = G.index.intersection(W.index); G, M, W = G.loc[c], M.loc[c], W.loc[c]
M["year"] = q.year.reindex(c).values; M["platform"] = [str(v).upper() for v in q.instrument_platform.reindex(c).tolist()]
A = G.values.astype(float); Wv = W.values.astype(float); rng = np.random.default_rng(0)
ok = (A.sum(1) > 0) & (Wv.sum(1) > 0) & M.year.notna().values & M.continent.notna().values
df = M[ok].copy(); Ai = A[ok]; Wi = Wv[ok]; keep = []
for e in df.env.unique():
    ii = np.where(df.env.values == e)[0]
    sel = np.concatenate([rng.choice(ii[df.project_accession.values[ii] == p], min(8, (df.project_accession.values[ii] == p).sum()), replace=False) for p in np.unique(df.project_accession.values[ii])])
    keep.append(rng.choice(sel, min(300, len(sel)), replace=False))
keep = np.concatenate(keep); df = df.iloc[keep].reset_index(drop=True); Ai = Ai[keep] / Ai[keep].sum(1, keepdims=True); Wi = Wi[keep]
df["year_c"] = df.year.astype(int).astype(str); n = len(df)
def gower(X):
    d = squareform(pdist(X, "braycurtis")); J = -0.5 * d**2; return J - J.mean(0) - J.mean(1)[:, None] + J.mean()
def dm(cols, numeric=()):
    parts = [np.ones(n)] + [pd.get_dummies(df[k], drop_first=True).values.astype(float) for k in cols] + [((df[k].astype(float) - df[k].astype(float).mean()) / df[k].astype(float).std()).values[:, None] for k in numeric]
    return np.column_stack(parts)
def r2(Gc, X):
    Q, _ = np.linalg.qr(X); return float(np.trace(Q.T @ Gc @ Q) / np.trace(Gc))
def adj(r, p): return 1 - (1 - r) * (n - 1) / (n - p - 1)
out = {"n_runs": n}
for nm, X in [("resistome", Ai), ("bacteriome", Wi)]:
    Gc = gower(X); r = {}
    for lab, cols, num in [("env", ["env"], ()), ("continent", ["continent"], ()), ("year_categorical", ["year_c"], ()), ("year_linear", [], ("year",)), ("platform", ["platform"], ()), ("all_year_cat", ["env", "continent", "year_c", "platform"], ()), ("all_year_lin", ["env", "continent", "platform"], ("year",))]:
        X_ = dm(cols, num); p = X_.shape[1] - 1; v = r2(Gc, X_); r[lab] = {"R2": round(v, 3), "adjR2": round(adj(v, p), 3), "df": p}
    # dispersion: distance of each run to its environment centroid in PCoA space
    w, V = np.linalg.eigh(Gc); pos = w > 1e-8; Z = V[:, pos] * np.sqrt(w[pos])
    dist = np.zeros(n)
    for e in df.env.unique():
        k = (df.env.values == e); dist[k] = np.linalg.norm(Z[k] - Z[k].mean(0), axis=1)
    groups = [dist[df.env.values == e] for e in df.env.unique()]; F = f_oneway(*groups)[0]; cnt = 0
    for _ in range(499):
        pe = rng.permutation(df.env.values); d2 = np.zeros(n)
        for e in df.env.unique(): k = pe == e; d2[k] = np.linalg.norm(Z[k] - Z[k].mean(0), axis=1)
        cnt += f_oneway(*[d2[pe == e] for e in df.env.unique()])[0] >= F
    r["dispersion"] = {"mean_dist_to_centroid": {e: round(float(dist[df.env.values == e].mean()), 3) for e in df.env.unique()}, "F": round(float(F), 2), "perm_p": round((cnt + 1) / 500, 3)}
    out[nm] = r; print(nm, json.dumps(r), flush=True)
json.dump(out, open("results/permanova_adjusted.json", "w"), indent=1)
