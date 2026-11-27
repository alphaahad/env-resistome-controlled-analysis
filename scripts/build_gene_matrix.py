"""Gene-level features for environment prediction. Keeps QC runs in 8 labelled environments (gut_unspecified dropped:
host unknown), caps each environment at 4,000 runs (seed 0), keeps genes present in >=1% of kept runs.
Usage: python build_gene_matrix.py <data_dir>"""
import sys, json, numpy as np, pandas as pd
D = sys.argv[1]
q = pd.read_parquet(f"{D}/processed/runs_qc_cov.parquet")
ENVS = ["human","animal_gut","sewage","soil","freshwater","marine","sediment","air_indoor"]
q = q[q.env.isin(ENVS) & (q.arg_load > 0)]
CAP = 4000
keep = pd.concat([g.sample(min(len(g), CAP), random_state=0) for _, g in q.groupby("env")])
a = pd.read_csv(f"{D}/ARG.tsv", sep="\t", usecols=["run_accession","refSequence","refSequence_length","fragmentCountAln","bacterial_fragment"])
a = a[a.run_accession.isin(keep.index)]
a["fpkm"] = a.fragmentCountAln/(a.refSequence_length/1e3)/(a.bacterial_fragment/1e6)
# collapse allele variants to gene family: 'tet(W)_4_AJ222769' -> 'tet(W)'
a["gene"] = a.refSequence.str.replace(r"_\d+_(?:[A-Z]{1,3}_)?[A-Za-z0-9.]+$", "", regex=True)
G = a.pivot_table(index="run_accession", columns="gene", values="fpkm", aggfunc="sum", fill_value=0.0)
prev = (G > 0).mean(); G = G.loc[:, prev >= 0.01]
G = G.reindex(keep.index).fillna(0.0)
meta = keep[["env","project_accession","continent","country","lat","lon","arg_load","arg_richness","bact_frag"]]
G.to_parquet(f"{D}/processed/gene_matrix.parquet"); meta.to_parquet(f"{D}/processed/gene_matrix_meta.parquet")
out = {"runs": len(G), "genes_kept": G.shape[1], "per_env": meta.env.value_counts().to_dict(),
       "projects_per_env": meta.groupby("env").project_accession.nunique().to_dict(),
       "runs_with_continent": int(meta.continent.notna().sum()),
       "continent_by_env": meta.groupby(["env","continent"]).size().unstack(fill_value=0).to_dict(orient="index")}
json.dump(out, open("results/gene_matrix_summary.json","w"), indent=1, default=int); print(json.dumps(out, indent=1, default=int))
