"""Build run-level resistome table: env group, location, year, ARG load (FPKM per million bacterial fragments), class loads.
Usage: python build_dataset.py <data_dir> <out_dir>"""
import sys, os, re, json, numpy as np, pandas as pd
D, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
MIN_BACT = 10_000   # QC: min bacterial fragments per run (decision logged in plan)

m = pd.read_csv(f"{D}/metadata.tsv", sep="\t", na_values=["NULL","Not available","not available","missing"], low_memory=False)
h = m.host.fillna("").str.lower()
rules = [  # first match wins
 ("sewage",      r"sewage|wastewater|activated sludge|anaerobic digester"),
 ("human",       r"^homo sapiens$|human gut|human feces|human skin|human oral"),
 ("gut_unspecified", r"^gut metagenome$|^feces metagenome$"),
 ("animal_gut",  r"pig gut|mouse gut|rat gut|bovine gut|chicken gut|insect gut|termite gut"),
 ("oral",        r"^oral metagenome$"),
 ("soil",        r"soil|rhizosphere|peat|compost"),
 ("marine",      r"marine metagenome|seawater|coral reef|ocean"),
 ("sediment",    r"sediment"),
 ("freshwater",  r"freshwater|lake water|riverine|river|groundwater|drinking water|aquatic|wetland"),
 ("air_indoor",  r"^air metagenome|indoor|built environment|dust"),
]
env = pd.Series("other", index=m.index)
for name, pat in reversed(rules):
    env[h.str.contains(pat, regex=True)] = name
m["env"] = env
def parse_loc(s):
    if not isinstance(s, str): return (np.nan, np.nan)
    r = re.match(r"\s*([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])", s)
    if not r: return (np.nan, np.nan)
    lat = float(r[1])*(1 if r[2]=="N" else -1); lon = float(r[3])*(1 if r[4]=="E" else -1)
    return (lat, lon) if abs(lat)<=90 and abs(lon)<=180 else (np.nan, np.nan)
ll = m.location.map(parse_loc); m["lat"] = [x[0] for x in ll]; m["lon"] = [x[1] for x in ll]
yr = pd.to_numeric(m.collection_date.astype(str).str[:4], errors="coerce")
m["year"] = yr.where(yr.between(1990, 2022))

a = pd.read_csv(f"{D}/ARG.tsv", sep="\t", usecols=["run_accession","refSequence","refSequence_length","fragmentCountAln","bacterial_fragment"])
bact = a.groupby("run_accession").bacterial_fragment.first()
dv = pd.read_csv(f"{D}/diversity.tsv", sep="\t")
# QC: runs with ARG hits use their bacterial_fragment; runs absent from ARG table but present in diversity had zero ARG hits.
# We cannot recover bacterial_fragment for zero-hit runs from ARG.tsv; check whether Phyla category_fragments matches it.
ph = dv[dv.category=="Phyla"].groupby("run_accession").category_fragments.first()
both = pd.concat([bact, ph], axis=1, join="inner"); both.columns=["bact","phyla"]
rel = (both.phyla/both.bact)
diag = {"phyla_over_bact_ratio_quantiles": rel.quantile([.05,.5,.95]).round(3).to_dict()}

a["fpkm"] = a.fragmentCountAln / (a.refSequence_length/1e3) / (a.bacterial_fragment/1e6)
tot = a.groupby("run_accession").agg(arg_load=("fpkm","sum"), arg_richness=("refSequence","nunique"))
an = pd.read_csv(f"{D}/ResFinder_anno.tsv", sep="\t")
cls = an[an.anno_type=="Class"][["gene","anno_value"]].rename(columns={"gene":"refSequence","anno_value":"cls"})
cls["cls"] = cls.cls.replace({"Fluoroquinolone":"Quinolone","Missing":"Unclassified","Steroid_antibacterial":"Other","Rifampicin":"Other"})
ac = a[["run_accession","refSequence","fpkm"]].merge(cls, on="refSequence")  # multi-class genes count in each class
cm = ac.pivot_table(index="run_accession", columns="cls", values="fpkm", aggfunc="sum", fill_value=0)
cm.columns = ["cls_"+c for c in cm.columns]

r = m.set_index("run_accession")[["project_accession","country","continent","lat","lon","year","host","env","instrument_platform","raw_reads"]]
r = r.join(tot).join(cm).join(bact.rename("bact_frag")).join(ph.rename("phyla_frag"))
r["has_arg_hits"] = r.arg_load.notna()
r["in_diversity"] = r.index.isin(dv.run_accession)
cols = [c for c in r.columns if c.startswith("cls_")]+["arg_load","arg_richness"]
r.loc[r.in_diversity & ~r.has_arg_hits, cols] = 0.0
r.to_parquet(f"{OUT}/runs_all.parquet")
qc = r[r.has_arg_hits & (r.bact_frag >= MIN_BACT)]
qc.to_parquet(f"{OUT}/runs_qc.parquet")
summ = {"runs_total": len(r), "runs_with_arg_hits": int(r.has_arg_hits.sum()),
        "runs_zero_hit_in_diversity": int((r.in_diversity & ~r.has_arg_hits).sum()),
        "min_bact_frag": MIN_BACT, "runs_qc": len(qc), "projects_qc": int(qc.project_accession.nunique()),
        "qc_by_env": qc.env.value_counts().to_dict(),
        "qc_by_env_with_latlon": qc[qc.lat.notna()].env.value_counts().to_dict(),
        "qc_by_env_countries": qc.groupby("env").country.nunique().to_dict(), **diag}
json.dump(summ, open(f"{OUT}/build_summary.json","w"), indent=1, default=str)
print(json.dumps(summ, indent=1, default=str))
print("\nsample hosts per env:"); print(r.groupby("env").host.agg(lambda s: s.value_counts().head(4).to_dict()).to_string())
