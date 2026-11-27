"""Does the resistome predict environment beyond which bacteria are present?
Feature sets on the SAME runs and SAME folds: ARG only (log10 FPKM+1), genus only (CLR of relative abundance),
ARG + genus. Evaluation: random, unseen-project (StratifiedGroupKFold), plus a 'hard pairs' subset
(freshwater / marine / sediment / soil) where environments are most confusable. Model: LightGBM.
Also: Mantel-style coupling between resistome and bacteriome distances within each environment.
Usage: python taxonomy_control.py <data_dir>"""
import sys, json, time, warnings, numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.metrics import balanced_accuracy_score, f1_score
from scipy.stats import spearmanr
from scipy.spatial.distance import pdist
from lightgbm import LGBMClassifier
warnings.filterwarnings("ignore")
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
W = pd.read_parquet(f"{D}/processed/genus_matrix.parquet")
common = G.index.intersection(W.index); G, M, W = G.loc[common], M.loc[common], W.loc[common]
Xa = np.log10(G.values + 1)
Wc = W.values + W.values[W.values > 0].min() / 2; L = np.log(Wc); Xt = L - L.mean(1, keepdims=True)   # CLR
Xb = np.column_stack([Xa, Xt]); y = M.env.values; grp = M.project_accession.values
def mk(): return LGBMClassifier(n_estimators=400, learning_rate=0.05, num_leaves=31, subsample=0.8, subsample_freq=1,
                                colsample_bytree=0.8, class_weight="balanced", random_state=0, n_jobs=-1, verbose=-1)
def run(mask, label):
    idx = np.where(mask)[0]; yy, gg = y[idx], grp[idx]; rows = []
    for scheme, sp in [("random", StratifiedKFold(5, shuffle=True, random_state=0).split(idx, yy)),
                       ("unseen_project", StratifiedGroupKFold(5, shuffle=True, random_state=0).split(idx, yy, gg))]:
        sp = list(sp)
        for name, X in [("ARG only", Xa), ("genus only", Xt), ("ARG + genus", Xb)]:
            t = time.time(); Xi = X[idx]
            for k, (tr, te) in enumerate(sp):
                m = mk().fit(Xi[tr], yy[tr]); p = m.predict(Xi[te]); lab = np.unique(yy[te])
                rows.append({"subset": label, "scheme": scheme, "features": name, "fold": k, "n_test": len(te),
                             "balanced_acc": balanced_accuracy_score(yy[te], p), "macro_f1": f1_score(yy[te], p, labels=lab, average="macro")})
            print(f"{label:11s} {scheme:15s} {name:12s} {time.time()-t:5.0f}s", flush=True)
    return rows
rows = run(np.ones(len(y), bool), "all 8 envs")
rows += run(np.isin(y, ["freshwater","marine","sediment","soil"]), "hard 4 envs")
R = pd.DataFrame(rows); R.to_csv("results/taxonomy_control_folds.csv", index=False)
S = R.groupby(["subset","scheme","features"]).agg(balanced_acc=("balanced_acc","mean"), sd=("balanced_acc","std"),
        macro_f1=("macro_f1","mean")).round(3).reset_index(); S.to_csv("results/taxonomy_control_summary.csv", index=False)
print(S.to_string(index=False))
# coupling: within each environment, 400 random runs, Bray-Curtis on ARG presence-weighted vs genus, Spearman of distances
rng = np.random.default_rng(0); cp = {}
for e in np.unique(y):
    ii = np.where(y == e)[0]
    if len(ii) < 60: continue
    ii = rng.choice(ii, min(400, len(ii)), replace=False)
    da = pdist(G.values[ii] / np.maximum(G.values[ii].sum(1, keepdims=True), 1e-12), "braycurtis")
    dt = pdist(W.values[ii], "braycurtis"); cp[e] = {"n": int(len(ii)), "spearman_arg_vs_genus_dist": round(float(spearmanr(da, dt)[0]), 3)}
json.dump(cp, open("results/resistome_taxonomy_coupling.json","w"), indent=1); print(json.dumps(cp, indent=1))
