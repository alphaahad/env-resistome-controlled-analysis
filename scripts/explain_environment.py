"""SHAP: which resistance genes mark each environment. Fits LightGBM (genes features) on all runs, explains a balanced
subsample (300 per env, seed 0). Usage: python explain_environment.py <data_dir>"""
import sys, numpy as np, pandas as pd, shap, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from lightgbm import LGBMClassifier
D = sys.argv[1]
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
X = pd.DataFrame(np.log10(G.values + 1), index=G.index, columns=G.columns); y = M.env.values
m = LGBMClassifier(n_estimators=400, learning_rate=0.05, num_leaves=31, subsample=0.8, subsample_freq=1, colsample_bytree=0.8,
                   class_weight="balanced", random_state=0, n_jobs=-1, verbose=-1).fit(X, y)
idx = np.concatenate([np.random.default_rng(0).permutation(np.where(y == e)[0])[:300] for e in m.classes_])
sv = shap.TreeExplainer(m).shap_values(X.iloc[idx])
sv = np.stack(sv, axis=-1) if isinstance(sv, list) else sv          # -> (n, features, classes)
an = pd.read_csv(f"{D}/ResFinder_anno.tsv", sep="\t"); an = an[an.anno_type == "Class"]
an["fam"] = an.gene.str.replace(r"_\d+_(?:[A-Z]{1,3}_)?[A-Za-z0-9.]+$", "", regex=True); fam_cls = an.groupby("fam").anno_value.agg(lambda s: "/".join(sorted(set(s))))
rows = []
for k, e in enumerate(m.classes_):
    own = y[idx] == e                                              # explain each class on its own samples
    imp = np.abs(sv[own, :, k]).mean(0); sign = np.sign(np.mean(sv[own, :, k] * (X.iloc[idx][own].values > 0), 0))
    for j in np.argsort(imp)[::-1][:8]:
        rows.append({"env": e, "gene": X.columns[j], "drug_class": fam_cls.get(X.columns[j], "?"), "mean_abs_shap": imp[j],
                     "prevalence_in_env": float((G.loc[M.env == e, X.columns[j]] > 0).mean()),
                     "prevalence_elsewhere": float((G.loc[M.env != e, X.columns[j]] > 0).mean())})
T = pd.DataFrame(rows).round(3); T.to_csv("results/env_top_genes_shap.csv", index=False); print(T.to_string(index=False))
