"""Fig 5: random vs unseen-project vs unseen-continent performance; Fig 6: unseen-project confusion matrix."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.metrics import confusion_matrix
S = pd.read_csv("results/env_prediction_summary.csv"); S = S[S.features == "genes"]
schemes = ["random","unseen_project","unseen_continent"]; names = ["random split","unseen projects","unseen continent"]
fig, ax = plt.subplots(figsize=(8,5)); w = .26
for i, (mdl, col) in enumerate([("majority","#bbb"),("logreg","#5d8aa8"),("lightgbm","#7d3c98")]):
    s = S[S.model == mdl].set_index("scheme").loc[schemes]
    ax.bar(np.arange(3) + (i-1)*w, s.balanced_acc, w, yerr=s.bal_sd, capsize=3, color=col, label=mdl)
    for x, v in zip(np.arange(3)+(i-1)*w, s.balanced_acc): ax.text(x, v+.03, f"{v:.2f}", ha="center", fontsize=8)
ax.set_xticks(range(3)); ax.set_xticklabels(names); ax.set_ylabel("balanced accuracy (mean ± SD over folds)")
ax.set_ylim(0, 1.05); ax.axhline(1/8, ls=":", c="k", lw=.8); ax.text(2.45, 1/8+.01, "chance (8 classes)", fontsize=7, ha="right")
ax.set_title("Predicting a sample's environment from its resistome"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/fig5_prediction_schemes.png", dpi=150); plt.close(fig)
O = pd.read_csv("results/env_prediction_oof_lightgbm.csv", index_col=0)
labs = ["human","animal_gut","sewage","air_indoor","soil","freshwater","sediment","marine"]
cm = confusion_matrix(O.env, O["genes|unseen_project"], labels=labs, normalize="true")
fig, ax = plt.subplots(figsize=(7.5,6.5)); im = ax.imshow(cm, cmap="Purples", vmin=0, vmax=1)
for i in range(8):
    for j in range(8): ax.text(j, i, f"{cm[i,j]:.2f}", ha="center", va="center", fontsize=8, color="w" if cm[i,j] > .6 else "k")
ax.set_xticks(range(8)); ax.set_xticklabels(labs, rotation=45, ha="right"); ax.set_yticks(range(8)); ax.set_yticklabels(labs)
ax.set_xlabel("predicted"); ax.set_ylabel("true"); ax.set_title("LightGBM, unseen projects (row-normalised)")
fig.colorbar(im, ax=ax, fraction=.046); fig.tight_layout(); fig.savefig("figures/fig6_confusion_unseen_project.png", dpi=150)
pd.DataFrame(cm, index=labs, columns=labs).round(3).to_csv("results/confusion_unseen_project.csv")
