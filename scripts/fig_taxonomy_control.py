"""Fig 9: ARG only vs genus only vs ARG+genus, random vs unseen-project, all 8 envs and the 4 hard envs."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
S = pd.read_csv("results/taxonomy_control_summary.csv")
feats = ["ARG only","genus only","ARG + genus"]; cols = ["#7d3c98","#27ae60","#34495e"]
fig, axes = plt.subplots(1, 2, figsize=(13, 5), sharey=True)
for ax, sub in zip(axes, ["all 8 envs", "hard 4 envs"]):
    d = S[S.subset == sub]; w = .26
    for i, (f, c) in enumerate(zip(feats, cols)):
        s = d[d.features == f].set_index("scheme").loc[["random","unseen_project"]]
        xs = np.arange(2) + (i-1)*w
        ax.bar(xs, s.balanced_acc, w, yerr=s.sd, capsize=3, color=c, label=f)
        for x, v in zip(xs, s.balanced_acc): ax.text(x, v+.03, f"{v:.2f}", ha="center", fontsize=8)
    ax.set_xticks(range(2)); ax.set_xticklabels(["random split","unseen projects"]); ax.set_title(sub)
    ax.set_ylim(0, 1.05); ax.axhline(1/(8 if sub.startswith("all") else 4), ls=":", c="k", lw=.8)
axes[0].set_ylabel("balanced accuracy (mean ± SD over folds)"); axes[0].legend(fontsize=8)
fig.suptitle("Does the resistome add information beyond which bacteria are present?")
fig.tight_layout(); fig.savefig("figures/fig9_taxonomy_control.png", dpi=150)
