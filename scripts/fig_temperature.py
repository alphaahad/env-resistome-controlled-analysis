"""Fig 4: temperature association. Left: forest plot (fold change in ARG load per +10 degC). Right: sewage site-level scatter.
Usage: python fig_temperature.py  (reads results/)"""
import json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
m = pd.read_csv("results/temperature_models.csv"); r = json.load(open("results/sewage_robustness.json"))
NAME={"M2":"all runs, study as random effect","M3":"within-study only"}
rows = [(f"{e}: {NAME[mod.split(' ')[0]]}", b, lo, hi) for e, mod, b, lo, hi in m[["env","model","beta_per10C","ci_lo","ci_hi"]].itertuples(index=False) if mod.startswith(("M2","M3"))]
rows += [("sewage: one point per site (adjusted)",)+(r["site_level_adj"]["beta_per10C"],*r["site_level_adj"]["ci"]),
         ("sewage: one point per country (adjusted)",)+(r["country_level_adj"]["beta_per10C"],*r["country_level_adj"]["ci"]),
         ("sewage: sites without Denmark",)+(r["site_level_adj_noDenmark"]["beta_per10C"],*r["site_level_adj_noDenmark"]["ci"]),
         ("sewage: 2016 global pilot only",)+(r["global_pilot_PRJEB13831_adj"]["beta_per10C"],*r["global_pilot_PRJEB13831_adj"]["ci"])]
fig,(a1,a2)=plt.subplots(1,2,figsize=(17,7),gridspec_kw={"width_ratios":[1.3,1]})
for i,(lab,b,lo,hi) in enumerate(rows[::-1]):
    col = "#7d3c98" if lab.startswith("sewage") else "#555"
    a1.errorbar(10**b, i, xerr=[[10**b-10**lo],[10**hi-10**b]], fmt="o", c=col, capsize=3)
a1.set_yticks(range(len(rows))); a1.set_yticklabels([x[0] for x in rows[::-1]], fontsize=9)
a1.axvline(1, c="k", lw=.8, ls="--"); a1.set_xscale("log"); a1.set_xticks([0.25,0.5,1,2,4]); a1.set_xticklabels(["0.25","0.5","1","2","4"]); a1.minorticks_off(); a1.set_xlabel("fold change in ARG load per +10 °C (95% CI)")
a1.set_title("Effect of +10 °C on ARG load; 1 = no effect\nSewage rows below use independent sites or countries", fontsize=9)
s = pd.read_csv("results/sewage_site_level.csv")
sc=a2.scatter(s.t10*10, s.y, c=np.log10(10**s.lgdp), cmap="viridis", s=18, alpha=.8)
fig.colorbar(sc, ax=a2, label="log10 GDP per capita (PPP)")
a2.set_xlabel("annual mean temperature at site (°C, WorldClim)"); a2.set_ylabel("log10 ARG load (site mean)")
a2.set_title(f"Sewage: {len(s)} sites, one point per site")
fig.tight_layout(); fig.savefig("figures/fig4_temperature.png", dpi=150)
