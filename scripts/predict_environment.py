"""RQ3: predict sample environment from its resistome; compare random CV with unseen-project and unseen-continent CV.
Features: 'genes' = log10(FPKM+1) of 422 gene families; 'genes+load' adds log10 total load and richness.
Models: majority baseline, logistic regression (standardised), LightGBM. Usage: python predict_environment.py <data_dir>"""
import sys, json, time, warnings, numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import balanced_accuracy_score, f1_score
from lightgbm import LGBMClassifier
warnings.filterwarnings("ignore")
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
X_g = np.log10(G.values + 1); y = M.env.values; groups = M.project_accession.values
X_gl = np.column_stack([X_g, np.log10(M.arg_load.values), M.arg_richness.values])
LAND = ["Africa","Asia","Europe","North America","Oceania","South America"]
def splits(scheme):
    if scheme == "random": return list(StratifiedKFold(5, shuffle=True, random_state=0).split(X_g, y))
    if scheme == "unseen_project": return list(StratifiedGroupKFold(5, shuffle=True, random_state=0).split(X_g, y, groups))
    out = []
    for c in LAND:  # hold out one land continent; ocean/unknown-continent runs only ever train
        te = np.where(M.continent.values == c)[0]; tr = np.where(M.continent.values != c)[0]
        # also drop training runs from projects that appear in the held-out continent (no project leakage)
        tr = tr[~np.isin(groups[tr], np.unique(groups[te]))]; out.append((tr, te))
    return out
def models():
    return {"majority": None,
            "logreg": make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, C=0.1, class_weight="balanced")),
            "lightgbm": LGBMClassifier(n_estimators=400, learning_rate=0.05, num_leaves=31, subsample=0.8, subsample_freq=1,
                                       colsample_bytree=0.8, class_weight="balanced", random_state=0, n_jobs=-1, verbose=-1)}
rows, oof = [], {}
for fs, X in [("genes", X_g), ("genes+load", X_gl)]:
    for scheme in ["random", "unseen_project", "unseen_continent"]:
        sp = splits(scheme)
        for name, mdl in models().items():
            if fs == "genes+load" and name == "majority": continue
            t = time.time(); pred = np.full(len(y), None, dtype=object)
            for k, (tr, te) in enumerate(sp):
                if name == "majority":
                    vals, cnt = np.unique(y[tr], return_counts=True); p = np.full(len(te), vals[cnt.argmax()])
                else:
                    mdl.fit(X[tr], y[tr]); p = mdl.predict(X[te])
                pred[te] = p
                lab = np.unique(y[te])
                rows.append({"features":fs,"scheme":scheme,"model":name,"fold":k,
                             "heldout": LAND[k] if scheme=="unseen_continent" else "",
                             "n_train":len(tr),"n_test":len(te),"n_classes_test":len(lab),
                             "balanced_acc":balanced_accuracy_score(y[te], p),
                             "macro_f1":f1_score(y[te], p, labels=lab, average="macro")})
            if name == "lightgbm": oof[f"{fs}|{scheme}"] = pred
            print(f"{fs:11s} {scheme:17s} {name:9s} {time.time()-t:6.0f}s", flush=True)
R = pd.DataFrame(rows); R.to_csv("results/env_prediction_folds.csv", index=False)
S = R.groupby(["features","scheme","model"]).agg(balanced_acc=("balanced_acc","mean"), bal_sd=("balanced_acc","std"),
        macro_f1=("macro_f1","mean"), f1_sd=("macro_f1","std"), folds=("fold","size")).round(3).reset_index()
S.to_csv("results/env_prediction_summary.csv", index=False); print(S.to_string(index=False))
O = pd.DataFrame(oof, index=G.index); O["env"] = y; O["project"] = groups; O["continent"] = M.continent.values
O.to_csv("results/env_prediction_oof_lightgbm.csv")
print(R[(R.scheme=="unseen_continent")&(R.model=="lightgbm")][["features","heldout","n_test","n_classes_test","balanced_acc","macro_f1"]].round(3).to_string(index=False))
