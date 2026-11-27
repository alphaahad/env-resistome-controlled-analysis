"""EDA figures 1-3 + summary stats. Usage: python eda_figures.py <runs_qc.parquet> <fig_dir> <results_dir>"""
import sys, os, json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
P, F, R = sys.argv[1:4]; os.makedirs(F, exist_ok=True); os.makedirs(R, exist_ok=True)
q = pd.read_parquet(P)
ENVS = ["human","gut_unspecified","animal_gut","sewage","soil","freshwater","marine","sediment","air_indoor"]
COL = dict(zip(ENVS, ["#c0392b","#e67e22","#8e5a2b","#7d3c98","#27ae60","#2e86c1","#154360","#7f8c8d","#d4ac0d"]))
q = q[q.env.isin(ENVS)].copy()
cls = [c for c in q.columns if c.startswith("cls_")]
zero = q[cls].sum(axis=1) == 0   # runs listed with hits but zero aligned fragments in every class
q = q[~zero].copy()
out = {"dropped_zero_class_sum": int(zero.sum())}
out |={"n_runs": len(q), "n_projects": int(q.project_accession.nunique())}

# Fig 1: sampling map (QC runs with coordinates)
fig, ax = plt.subplots(figsize=(12,6))
for e in ENVS:
    s = q[(q.env==e) & q.lat.notna()]
    ax.scatter(s.lon, s.lat, s=4, alpha=.5, c=COL[e], label=f"{e} ({len(s):,})", rasterized=True)
ax.add_patch(plt.Rectangle((34,12),30,26,fill=False,ls="--",lw=1.2,ec="k"))  # Gulf/Arabian Peninsula box
ax.add_patch(plt.Rectangle((60,5),38,32,fill=False,ls=":",lw=1.2,ec="k"))   # South Asia box
gulf = q[q.lat.between(12,38)&q.lon.between(34,64)]; sa = q[q.lat.between(5,37)&q.lon.between(60,98)]
out["runs_in_gulf_box"] = len(gulf); out["runs_in_south_asia_box"] = len(sa)
out["gulf_box_by_env"] = gulf.env.value_counts().to_dict(); out["south_asia_box_by_env"] = sa.env.value_counts().to_dict()
ax.set_xlim(-180,180); ax.set_ylim(-90,90); ax.set_xlabel("longitude"); ax.set_ylabel("latitude")
ax.set_title("Quality-filtered metagenomes with coordinates (dashed: Arabian Peninsula/Gulf; dotted: South Asia)")
ax.legend(markerscale=3, fontsize=8, loc="lower left", ncol=3); ax.grid(alpha=.2)
fig.tight_layout(); fig.savefig(f"{F}/fig1_sampling_map.png", dpi=150); plt.close(fig)

# Composition: class shares + CLR (pseudocount = half the smallest nonzero value)
X = q[cls].to_numpy(); X = X/ X.sum(1, keepdims=True)
eps = X[X>0].min()/2; L = np.log(X+eps); C = L - L.mean(1, keepdims=True)
names = [c[4:] for c in cls]

# Fig 2: PCA of CLR profiles (balanced subsample, max 1500 per env, seed 0)
idx = np.concatenate([np.random.default_rng(0).permutation(np.where(q.env.values==e)[0])[:1500] for e in ENVS])
pca = PCA(2, random_state=0).fit(C[idx]); Z = pca.transform(C[idx])
out["pca_explained_var"] = pca.explained_variance_ratio_.round(3).tolist()
fig, ax = plt.subplots(figsize=(8,7))
for e in ENVS:
    k = q.env.values[idx]==e; ax.scatter(Z[k,0], Z[k,1], s=5, alpha=.5, c=COL[e], label=e, rasterized=True)
ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})"); ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
ax.set_title("Resistome drug-class composition (CLR), by environment"); ax.legend(markerscale=3, fontsize=8)
fig.tight_layout(); fig.savefig(f"{F}/fig2_pca_env.png", dpi=150); plt.close(fig)

# Fig 3: heatmap of median class share per env (percent), + total load boxplot
share = pd.DataFrame(X*100, columns=names, index=q.index); share["env"]=q.env.values
med = share.groupby("env")[names].mean().loc[ENVS]
keep = med.max().sort_values(ascending=False).index[:14]; med = med[keep]
fig, (a1,a2) = plt.subplots(1,2, figsize=(16,6), gridspec_kw={"width_ratios":[2.2,1]})
im = a1.imshow(med.values, cmap="viridis", aspect="auto"); fig.colorbar(im, ax=a1, label="mean share of ARG load (%)")
a1.set_xticks(range(len(keep))); a1.set_xticklabels(keep, rotation=60, ha="right", fontsize=8)
a1.set_yticks(range(len(ENVS))); a1.set_yticklabels(ENVS)
for i in range(med.shape[0]):
    for j in range(med.shape[1]): a1.text(j,i,f"{med.values[i,j]:.0f}",ha="center",va="center",fontsize=7,color="w" if med.values[i,j]<40 else "k")
a1.set_title("Drug-class composition by environment")
lg = [np.log10(q.loc[q.env==e,"arg_load"]) for e in ENVS]
a2.boxplot(lg, orientation="horizontal", tick_labels=ENVS, showfliers=False); a2.set_xlabel("log10 total ARG load (FPKM per M bacterial fragments)")
a2.set_title("Total ARG load (runs with ≥1 ARG hit)")
fig.tight_layout(); fig.savefig(f"{F}/fig3_class_heatmap_load.png", dpi=150); plt.close(fig)
med.round(2).to_csv(f"{R}/class_share_by_env.csv")
stats = q.groupby("env").agg(runs=("arg_load","size"), projects=("project_accession","nunique"), countries=("country","nunique"),
    median_load=("arg_load","median"), q25=("arg_load", lambda s: s.quantile(.25)), q75=("arg_load", lambda s: s.quantile(.75)),
    median_richness=("arg_richness","median")).loc[ENVS].round(1)
stats.to_csv(f"{R}/load_by_env.csv"); print(stats.to_string())
json.dump(out, open(f"{R}/eda_summary.json","w"), indent=1); print(json.dumps(out, indent=1))
