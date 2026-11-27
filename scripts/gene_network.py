"""RQ4: bridge genes and a within-environment co-occurrence network. Usage: python gene_network.py <data_dir>
Bridge genes: project-weighted prevalence (mean of per-project prevalence, projects with >=3 runs) >=10% in a host
environment (human/animal_gut) AND >=10% in a natural one (soil/freshwater/marine/sediment).
Network: phi correlation of presence after centring by environment (so shared habitat alone does not create edges);
edge if phi>=0.4 in >=90% of 50 project-level bootstrap resamples."""
import sys, json, numpy as np, pandas as pd, networkx as nx
D = sys.argv[1]; rng = np.random.default_rng(0)
G = pd.read_parquet(f"{D}/processed/gene_matrix.parquet"); M = pd.read_parquet(f"{D}/processed/gene_matrix_meta.parquet").loc[G.index]
B = (G > 0).astype(float); ENV = M.env.values; PRJ = M.project_accession.values
an = pd.read_csv(f"{D}/ResFinder_anno.tsv", sep="\t"); an = an[an.anno_type == "Class"]
an["fam"] = an.gene.str.replace(r"_\d+_(?:[A-Z]{1,3}_)?[A-Za-z0-9.]+$", "", regex=True)
fam_cls = an.groupby("fam").anno_value.agg(lambda s: "/".join(sorted(set(s))))
HOST, NAT = ["human","animal_gut"], ["soil","freshwater","marine","sediment"]
envs = ["human","animal_gut","sewage","air_indoor"] + NAT
# project-weighted prevalence
pp = B.groupby([ENV, PRJ]).mean(); n = B.groupby([ENV, PRJ]).size()
pw = pp[n.values >= 3].groupby(level=0).mean().T[envs]          # genes x envs
raw = B.groupby(ENV).mean().T[envs]
br = pd.DataFrame({"drug_class": [fam_cls.get(g, "?") for g in pw.index]}, index=pw.index)
br["host_max"] = pw[HOST].max(1); br["natural_max"] = pw[NAT].max(1); br["sewage"] = pw["sewage"]
p = pw.clip(lower=1e-9).div(pw.sum(1), axis=0); br["breadth_entropy"] = (-(p * np.log(p)).sum(1) / np.log(len(envs))).round(3)
br["bridge"] = (br.host_max >= .10) & (br.natural_max >= .10)
br["bridge_with_sewage"] = br.bridge & (br.sewage >= .10)
br = br.join(pw.add_prefix("pw_")).join(raw.add_prefix("raw_")).sort_values("breadth_entropy", ascending=False)
br.round(3).to_csv("results/bridge_genes.csv")
# within-environment co-occurrence network
keep = B.columns[B.mean() >= .02]; Bk = B[keep].values
Bc = Bk - pd.DataFrame(Bk).groupby(ENV).transform("mean").values      # centre within environment
def phi(X):
    X = X - X.mean(0); s = np.sqrt((X**2).sum(0)); s[s == 0] = np.inf
    return (X.T @ X) / np.outer(s, s)
uniq = np.unique(PRJ); idx_by = {p: np.where(PRJ == p)[0] for p in uniq}
full = phi(Bc); hits = np.zeros_like(full); REPS = 50
for r in range(REPS):
    take = np.concatenate([idx_by[p] for p in rng.choice(uniq, len(uniq), replace=True)])
    hits += phi(Bc[take]) >= .4
stable = (hits / REPS >= .9) & (full >= .4); np.fill_diagonal(stable, False)
N = nx.Graph()
for i, g in enumerate(keep):
    N.add_node(g, drug_class=fam_cls.get(g, "?"), home_env=pw.loc[g].idxmax(), bridge=bool(br.loc[g, "bridge"]))
ii, jj = np.where(np.triu(stable))
for i, j in zip(ii, jj): N.add_edge(keep[i], keep[j], phi=float(full[i, j]), boot_frac=float(hits[i, j] / REPS))
N.remove_nodes_from([v for v in list(N) if N.degree(v) == 0])
comms = nx.algorithms.community.greedy_modularity_communities(N, weight="phi") if N.number_of_edges() else []
cid = {v: k for k, c in enumerate(comms) for v in c}
btw = nx.betweenness_centrality(N, weight=None)
nodes = pd.DataFrame([{"gene": v, **N.nodes[v], "degree": N.degree(v), "betweenness": btw[v], "community": cid.get(v)} for v in N]).sort_values("betweenness", ascending=False)
nodes.round(4).to_csv("results/network_nodes.csv", index=False)
pd.DataFrame([{"a": a, "b": b, **d} for a, b, d in N.edges(data=True)]).round(3).to_csv("results/network_edges.csv", index=False)
mix = nodes.groupby("community").agg(size=("gene","size"), home_envs=("home_env", lambda s: s.value_counts().to_dict()),
        classes=("drug_class", lambda s: s.value_counts().head(3).to_dict()), genes=("gene", lambda s: ", ".join(s.head(8))))
out = {"genes_in_matrix": int(B.shape[1]), "genes_tested_network(prev>=2%)": int(len(keep)), "bridge_genes": int(br.bridge.sum()),
       "bridge_with_sewage": int(br.bridge_with_sewage.sum()), "network_nodes": N.number_of_nodes(), "network_edges": N.number_of_edges(),
       "communities": len(comms), "top_bridges": br[br.bridge].sort_values("natural_max", ascending=False).head(12)[["drug_class","host_max","natural_max","sewage"]].round(3).to_dict(orient="index"),
       "top_betweenness": nodes.head(10)[["gene","drug_class","home_env","bridge","degree","betweenness"]].round(3).to_dict(orient="records")}
json.dump(out, open("results/network_summary.json","w"), indent=1, default=str); print(json.dumps(out, indent=1, default=str))
mix.to_csv("results/network_communities.csv"); print(mix.to_string())
nx.write_graphml(N, "results/arg_network.graphml")
