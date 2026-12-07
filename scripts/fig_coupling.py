"""Fig 10: resistome-bacteriome coupling vs ARG richness (matched bands). Usage: python fig_coupling.py"""
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = json.load(open("results/coupling_richness.json")); bands = ["3-9", "10-24", "25-49", "50-999"]; lab = ["3-9", "10-24", "25-49", "50+"]
COL = {"human":"#c0392b","animal_gut":"#8e5a2b","sewage":"#7d3c98","soil":"#27ae60","freshwater":"#2e86c1","marine":"#154360","sediment":"#7f8c8d","air_indoor":"#d4ac0d"}
fig, ax = plt.subplots(figsize=(9, 6))
for e, d in r.items():
    pts = [(i, d[b]) for i, b in enumerate(bands) if d.get(b)]
    if not pts: continue
    ax.errorbar([i for i, _ in pts], [v[0] for _, v in pts], yerr=[[v[0]-v[1] for _, v in pts], [v[2]-v[0] for _, v in pts]], marker="o", c=COL[e], label=e, capsize=3, lw=1.5)
ax.set_xticks(range(4)); ax.set_xticklabels(lab); ax.set_xlabel("ARG genes detected per run (richness band)")
ax.set_ylabel("coupling: Spearman, resistome vs bacteria distances"); ax.set_ylim(0, 0.9); ax.grid(alpha=.25)
ax.set_title("Coupling mostly rises with detection depth (marine and sediment stay low)\nBars: spread over 20 resamples; points with few runs are less certain", fontsize=10)
ax.legend(fontsize=8, ncol=2); fig.tight_layout(); fig.savefig("figures/fig10_coupling_by_richness.png", dpi=150)
