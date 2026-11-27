"""PERMANOVA (own implementation, Gower-centred Bray-Curtis). Sample: <=8 runs/project, <=300 runs/env.
Marginal R2 per factor + sequential R2 (env, +continent, +year, +platform). Marginal p-values by permuting factor
labels ACROSS PROJECTS (project-level mode label), 499 perms -> respects pseudo-replication."""
import sys, json, numpy as np, pandas as pd
from scipy.spatial.distance import pdist, squareform
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
W = pd.read_parquet(f"{D}/processed/genus_matrix.parquet"); q = pd.read_parquet(f"{D}/processed/runs_qc_cov.parquet")
c = G.index.intersection(W.index); G, M, W = G.loc[c], M.loc[c], W.loc[c]
M["year"] = q.year.reindex(c).values; M["platform"] = [str(v).upper() for v in q.instrument_platform.reindex(c).tolist()]
M["rich"] = (G.values > 0).sum(1)
A = G.values.astype(float); Wv = W.values.astype(float)
rng = np.random.default_rng(0)
def design(df, cols):
    return np.column_stack([np.ones(len(df))] + [pd.get_dummies(df[k], drop_first=True).values.astype(float) for k in cols])
def r2(Gc, X):
    Q, _ = np.linalg.qr(X); return float(np.trace(Q.T @ Gc @ Q) / np.trace(Gc))
def gower(X):
    d = squareform(pdist(X, "braycurtis")); J = d**2 * -0.5
    return J - J.mean(0) - J.mean(1)[:, None] + J.mean()
def run(label, minrich):
    ok = (A.sum(1) > 0) & (Wv.sum(1) > 0) & (M.rich.values >= minrich) & M.year.notna().values & (M.continent.notna()).values
    df = M[ok].copy(); Ai = A[ok]; Wi = Wv[ok]
    keep = []
    for e in df.env.unique():
        ii = np.where(df.env.values == e)[0]
        sel = np.concatenate([rng.choice(ii[df.project_accession.values[ii] == p], min(8, (df.project_accession.values[ii] == p).sum()), replace=False) for p in np.unique(df.project_accession.values[ii])])
        keep.append(rng.choice(sel, min(300, len(sel)), replace=False))
    keep = np.concatenate(keep); df = df.iloc[keep].reset_index(drop=True); Ai = Ai[keep]; Wi = Wi[keep]
    Ai = Ai / Ai.sum(1, keepdims=True)
    df["year"] = df.year.astype(int).astype(str)
    out = {"n_runs": int(len(df)), "n_projects": int(df.project_accession.nunique()), "per_env": df.env.value_counts().to_dict()}
    facs = ["env", "continent", "year", "platform"]
    for nm, X in [("resistome", Ai), ("bacteriome", Wi)]:
        Gc = gower(X); r = {"marginal": {}, "sequential": {}}
        for f in facs: r["marginal"][f] = round(r2(Gc, design(df, [f])), 3)
        prev = 0.0
        for i, f in enumerate(facs):
            tot = r2(Gc, design(df, facs[:i + 1])); r["sequential"][f] = round(tot - prev, 3); prev = tot
        r["total_4_factors"] = round(prev, 3)
        # project-level permutation p for marginal env and continent
        pm = df.groupby("project_accession")[["env", "continent"]].agg(lambda s: s.mode().iloc[0])
        ps = {}
        for f in ["env", "continent"]:
            obs = r["marginal"][f]; cnt = 0
            for _ in range(499):
                perm = pd.Series(rng.permutation(pm[f].values), index=pm.index)
                dd = df.copy(); dd[f] = df.project_accession.map(perm).values
                cnt += r2(Gc, design(dd, [f])) >= obs
            ps[f] = round((cnt + 1) / 500, 3)
        r["perm_p_project_level"] = ps; out[nm] = r
    print(label, json.dumps(out), flush=True); return out
res = {"all_runs": run("all", 0), "richness_ge10": run("rich>=10", 10)}
json.dump(res, open("results/permanova.json", "w"), indent=1)
