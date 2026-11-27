"""Robustness of the sewage temperature association. Usage: python sewage_robustness.py <runs_qc_cov.parquet>"""
import sys, json, warnings, numpy as np, pandas as pd, statsmodels.formula.api as smf
warnings.filterwarnings("ignore")
q = pd.read_parquet(sys.argv[1])
d = q[(q.env=="sewage") & q.temp_c.notna() & (q.arg_load>0)].copy()
d["y"]=np.log10(d.arg_load); d["t10"]=d.temp_c/10; d["lbact"]=np.log10(d.bact_frag); d["lgdp"]=np.log10(d.gdp_pc_ppp)
d["site"]=d.lat.round(2).astype(str)+","+d.lon.round(2).astype(str)
out = {"runs":len(d),"sites":int(d.site.nunique()),"projects":int(d.project_accession.nunique()),
       "top_projects":d.project_accession.value_counts().head(5).to_dict(),"top_countries":d.country.value_counts().head(5).to_dict()}
def fit(df, f, label, groups=None):
    r = smf.ols(f, df).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df[groups])[0]}) if groups else smf.ols(f, df).fit(cov_type="HC3")
    b,se=r.params["t10"],r.bse["t10"]; out[label]={"beta_per10C":round(b,3),"ci":[round(b-1.96*se,3),round(b+1.96*se,3)],"p":float(f"{r.pvalues['t10']:.2g}"),"n":int(r.nobs)}
# 1. one row per site (mean over runs), adjusted for GDP + sanitation, HC3 SE
s = d.groupby("site").agg(y=("y","mean"),t10=("t10","first"),lbact=("lbact","mean"),lgdp=("lgdp","first"),san=("sanitation_basic_pct","first"),country=("country","first")).dropna()
fit(s,"y ~ t10 + lbact + lgdp + san","site_level_adj")
fit(s,"y ~ t10 + lbact + lgdp + san","site_level_adj_clusterCountry",groups="country")
# 2. one row per country
c = s.groupby("country").mean(numeric_only=True); fit(c,"y ~ t10 + lbact + lgdp + san","country_level_adj")
# 3. excluding Denmark (largest country)
fit(s[s.country!="Denmark"],"y ~ t10 + lbact + lgdp + san","site_level_adj_noDenmark",groups="country")
# 4. only the 2016 global sewage pilot (PRJEB13831), one sample per city, ~62 countries
g = d[d.project_accession=="PRJEB13831"].dropna(subset=["lgdp","sanitation_basic_pct"])
fit(g,"y ~ t10 + lbact + lgdp + sanitation_basic_pct","global_pilot_PRJEB13831_adj",groups="country")
# 5. leave-one-project-out on site-level data for the 5 biggest projects
s2 = d.groupby(["site","project_accession"]).agg(y=("y","mean"),t10=("t10","first"),lbact=("lbact","mean"),lgdp=("lgdp","first"),san=("sanitation_basic_pct","first"),country=("country","first")).dropna().reset_index()
lopo={}
for p in d.project_accession.value_counts().head(5).index:
    r = smf.ols("y ~ t10 + lbact + lgdp + san", s2[s2.project_accession!=p]).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(s2[s2.project_accession!=p].country)[0]})
    lopo[p]=round(r.params["t10"],3)
out["leave_one_project_out_beta"]=lopo
json.dump(out, open("results/sewage_robustness.json","w"), indent=1); print(json.dumps(out, indent=1))
s.to_csv("results/sewage_site_level.csv")
