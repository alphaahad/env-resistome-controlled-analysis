"""Robust resistome-bacteriome coupling per environment.
A) pooled, project-balanced (<=15 runs/project, <=400 runs), 30 resamples -> mean + 2.5/97.5 pct
B) within-project: Spearman per project (>=20 runs, 30 sampled), mean over projects, bootstrap CI over projects
C) same as A restricted to Illumina runs; plus platform mix
D) between-project: coupling of project-mean profiles (cluster-level)"""
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
from scipy.spatial.distance import pdist
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
W = pd.read_parquet(f"{D}/processed/genus_matrix.parquet")
q = pd.read_parquet(f"{D}/processed/runs_qc_cov.parquet")
c = G.index.intersection(W.index); G, M, W = G.loc[c], M.loc[c], W.loc[c]
plat = np.array([str(v).upper() for v in q.instrument_platform.reindex(c).fillna("NA").tolist()], dtype=object)
A = G.values.astype(float); Wv = W.values.astype(float)
ok = (A.sum(1) > 0) & (Wv.sum(1) > 0)
A = A / np.maximum(A.sum(1, keepdims=True), 1e-12)
y = M.env.values; grp = M.project_accession.values
def rho(ii):
    if len(ii) < 20: return np.nan
    return spearmanr(pdist(A[ii], "braycurtis"), pdist(Wv[ii], "braycurtis"))[0]
def balanced(ii, rng, per=15, cap=400):
    out = []
    for p in np.unique(grp[ii]):
        jj = ii[grp[ii] == p]; out.append(rng.choice(jj, min(per, len(jj)), replace=False))
    out = np.concatenate(out); return rng.choice(out, min(cap, len(out)), replace=False)
rng = np.random.default_rng(0); res = {}
for e in np.unique(y):
    base = np.where((y == e) & ok)[0]
    if len(base) < 60: continue
    r = {"n_runs": int(len(base)), "n_projects": int(len(np.unique(grp[base]))),
         "platform_share": pd.Series(plat[base]).value_counts(normalize=True).round(3).head(3).to_dict()}
    # A
    a = [rho(balanced(base, rng)) for _ in range(30)]
    r["A_pooled_balanced"] = [round(float(np.nanmean(a)), 3), *np.nanpercentile(a, [2.5, 97.5]).round(3).tolist()]
    # B
    pr = []
    for p in np.unique(grp[base]):
        jj = base[grp[base] == p]
        if len(jj) >= 20: pr.append(rho(rng.choice(jj, min(30, len(jj)), replace=False)))
    pr = np.array([v for v in pr if not np.isnan(v)])
    if len(pr) >= 3:
        bs = [rng.choice(pr, len(pr)).mean() for _ in range(2000)]
        r["B_within_project"] = [round(float(pr.mean()), 3), *np.percentile(bs, [2.5, 97.5]).round(3).tolist()]; r["B_n_projects"] = int(len(pr))
    else: r["B_within_project"] = None; r["B_n_projects"] = int(len(pr))
    # C
    il = base[np.array(["ILLUMINA" in s for s in plat[base]])]
    if len(il) >= 60 and len(np.unique(grp[il])) >= 3:
        cc = [rho(balanced(il, rng)) for _ in range(30)]
        r["C_illumina_only"] = [round(float(np.nanmean(cc)), 3), *np.nanpercentile(cc, [2.5, 97.5]).round(3).tolist()]; r["C_n_runs"] = int(len(il))
    else: r["C_illumina_only"] = None
    # D
    ps = np.unique(grp[base]); ps = [p for p in ps if (grp[base] == p).sum() >= 5]
    if len(ps) >= 10:
        PA = np.array([A[base[grp[base] == p]].mean(0) for p in ps]); PW = np.array([Wv[base[grp[base] == p]].mean(0) for p in ps])
        r["D_between_project"] = [round(float(spearmanr(pdist(PA, "braycurtis"), pdist(PW, "braycurtis"))[0]), 3), len(ps)]
    else: r["D_between_project"] = None
    res[e] = r; print(e, json.dumps(r), flush=True)
json.dump(res, open("results/coupling_robust.json", "w"), indent=1)
