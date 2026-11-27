import sys, pandas as pd
m = pd.read_csv(sys.argv[1], sep="\t", na_values=["NULL","Not available"], low_memory=False)
for p in ["PRJEB40798","PRJEB40816","PRJEB40815","PRJEB27621","PRJEB51229","ERP015409","PRJEB13831"]:
    s = m[m.project_accession==p]
    print(p, len(s), "runs", s.host.value_counts().head(2).to_dict(), "countries", s.country.nunique())
sw = m[m.host.str.lower().str.contains("sewage|wastewater")]
yr = pd.to_numeric(sw.collection_date.astype(str).str[:4], errors="coerce")
print("sewage year range (sane)", yr[(yr>1990)&(yr<2023)].min(), yr[(yr>1990)&(yr<2023)].max())
per = sw.groupby("country").size()
print("sewage countries with >=3 runs:", (per>=3).sum(), "| continents:", sw.continent.value_counts().to_dict())
hs = m[m.host=="Homo sapiens"]
print("Homo sapiens runs:", len(hs), "projects", hs.project_accession.nunique())
mar = m[m.host.str.contains("marine|seawater", case=False)]
yr = pd.to_numeric(mar.collection_date.astype(str).str[:4], errors="coerce")
print("marine with location & sane date:", (mar.location.notna() & yr.between(1990,2022)).sum(), "projects", mar.project_accession.nunique())
