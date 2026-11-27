import sys, pandas as pd
m = pd.read_csv(sys.argv[1], sep="\t", na_values=["NULL"], low_memory=False)
print("rows", len(m), "projects", m.project_accession.nunique(), "samples", m.sample_accession.nunique())
print("\nnon-null fraction:\n", m.notna().mean().round(3).to_string())
print("\ntop 'host' (environment/scientific name):\n", m.host.value_counts().head(30).to_string())
print("\nexample location values:", m.location.dropna().sample(8, random_state=0).tolist())
print("\ncollection_date examples:", m.collection_date.dropna().sample(8, random_state=0).tolist())
yr = pd.to_numeric(m.collection_date.astype(str).str[:4], errors="coerce")
print("year range", yr.min(), yr.max(), "parsable", yr.notna().mean().round(3))
env = m.host.fillna("NA").str.lower()
groups = {"sewage/wastewater": env.str.contains("sewage|wastewater"),
          "human gut": env.str.contains("human gut|gut metagenome|feces metagenome|fecal") | (env=="homo sapiens"),
          "soil": env.str.contains("soil|rhizosphere"),
          "marine/freshwater": env.str.contains("marine|seawater|freshwater|aquatic|lake|river")}
for g, mask in groups.items():
    sub = m[mask]
    print(f"\n== {g}: runs {len(sub)}, projects {sub.project_accession.nunique()}, with country {sub.country.notna().mean():.2f}, with location {sub.location.notna().mean():.2f}, with date {sub.collection_date.notna().mean():.2f}, countries {sub.country.nunique()}")
    print("   top countries:", sub.country.value_counts().head(8).to_dict())
me = ["India","Pakistan","United Arab Emirates","Saudi Arabia","Qatar","Oman","Kuwait","Bahrain","Bangladesh","Iran","Israel","Egypt"]
c = m.country.fillna("")
for k in me:
    s = m[c.str.contains(k)]
    if len(s): print(k, len(s), "runs; env:", s.host.value_counts().head(4).to_dict())
print("\ncountry value examples:", m.country.dropna().unique()[:15])
