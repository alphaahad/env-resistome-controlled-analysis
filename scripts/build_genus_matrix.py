"""Stream rRNA.tsv (6.4 GB), keep only runs in the gene matrix, build genus relative-abundance features.
Genus relative abundance = genus fragments / total fragments assigned to any genus in that run.
Keeps genera present (>0) in >=1% of runs. Usage: python build_genus_matrix.py <data_dir>"""
import sys, json, numpy as np, pandas as pd
D = sys.argv[1]
keep = set(pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").index)
parts = []; seen = 0
for ch in pd.read_csv(f"{D}/rRNA.tsv", sep="\t", usecols=["run_accession","genus_name","fragmentCountAln"],
                      chunksize=5_000_000, na_values=["NULL"]):
    seen += len(ch); ch = ch[ch.run_accession.isin(keep) & ch.genus_name.notna()]
    if len(ch): parts.append(ch.groupby(["run_accession","genus_name"], as_index=False).fragmentCountAln.sum())
    print(f"rows read {seen:,}", flush=True)
x = pd.concat(parts).groupby(["run_accession","genus_name"], as_index=False).fragmentCountAln.sum()
# relative abundance and prevalence filter computed on the long (sparse) table BEFORE going dense
x["rel"] = x.fragmentCountAln / x.groupby("run_accession").fragmentCountAln.transform("sum")
x = x[x.fragmentCountAln > 0]
n_runs = x.run_accession.nunique()
prev = x.groupby("genus_name").run_accession.nunique() / n_runs
x = x[x.genus_name.isin(prev.index[prev >= 0.01])]
W = x.pivot(index="run_accession", columns="genus_name", values="rel").fillna(0.0).astype("float32")
idx = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").index
W = W.reindex(idx)                                  # runs with no genus assignment become all-NaN; drop them
ok = W.notna().all(axis=1) & (W.sum(axis=1) > 0)
W[ok].to_parquet(f"{D}/processed/genus_matrix.parquet")
out = {"runs_in_gene_matrix": len(idx), "runs_with_genus_data": int(ok.sum()), "runs_missing": int((~ok).sum()),
       "genera_kept": int(W.shape[1]), "rows_scanned": seen}
json.dump(out, open("results/genus_matrix_summary.json","w"), indent=1); print(out)
