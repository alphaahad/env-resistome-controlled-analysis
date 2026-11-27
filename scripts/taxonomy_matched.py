"""Matched-feature control: top-416 genera (by run prevalence) vs 416 ARG genes. Same folds as taxonomy_control.py."""
import sys, time, warnings, numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.metrics import balanced_accuracy_score, f1_score
from lightgbm import LGBMClassifier
warnings.filterwarnings("ignore")
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
W = pd.read_parquet(f"{D}/processed/genus_matrix.parquet")
c = G.index.intersection(W.index); G, M, W = G.loc[c], M.loc[c], W.loc[c]
top = (W.values > 0).mean(0).argsort()[::-1][:G.shape[1]]; Wt = W.values[:, top]
Xa = np.log10(G.values + 1)
Wr = Wt / np.maximum(Wt.sum(1, keepdims=True), 1e-12)          # renormalise over kept genera
Wc = Wr + Wr[Wr > 0].min() / 2; L = np.log(Wc); Xt = L - L.mean(1, keepdims=True)
Xb = np.column_stack([Xa, Xt]); y = M.env.values; grp = M.project_accession.values
def mk(): return LGBMClassifier(n_estimators=400, learning_rate=0.05, num_leaves=31, subsample=0.8, subsample_freq=1,
                                colsample_bytree=0.8, class_weight="balanced", random_state=0, n_jobs=-1, verbose=-1)
rows = []
for label, mask in [("all 8 envs", np.ones(len(y), bool)), ("hard 4 envs", np.isin(y, ["freshwater","marine","sediment","soil"]))]:
    idx = np.where(mask)[0]; yy, gg = y[idx], grp[idx]
    for scheme, sp in [("random", StratifiedKFold(5, shuffle=True, random_state=0).split(idx, yy)),
                       ("unseen_project", StratifiedGroupKFold(5, shuffle=True, random_state=0).split(idx, yy, gg))]:
        sp = list(sp)
        for name, X in [("genus416 only", Xt), ("ARG + genus416", Xb)]:
            t = time.time(); Xi = X[idx]
            for k, (tr, te) in enumerate(sp):
                p = mk().fit(Xi[tr], yy[tr]).predict(Xi[te])
                rows.append({"subset": label, "scheme": scheme, "features": name, "fold": k,
                             "balanced_acc": balanced_accuracy_score(yy[te], p), "macro_f1": f1_score(yy[te], p, labels=np.unique(yy[te]), average="macro")})
            print(f"{label:11s} {scheme:15s} {name:15s} {time.time()-t:5.0f}s", flush=True)
R = pd.DataFrame(rows); R.to_csv("results/taxonomy_matched_folds.csv", index=False)
S = R.groupby(["subset","scheme","features"]).agg(balanced_acc=("balanced_acc","mean"), sd=("balanced_acc","std"), macro_f1=("macro_f1","mean")).round(3).reset_index()
S.to_csv("results/taxonomy_matched_summary.csv", index=False); print(S.to_string(index=False))
