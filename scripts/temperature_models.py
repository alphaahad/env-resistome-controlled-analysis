"""RQ2: is ARG load associated with local annual mean temperature, within each environment?
Outcome: log10 ARG load (runs with >=1 ARG hit, QC'd). Temperature per +10 degC (WorldClim BIO1).
M1 naive OLS (SE clustered by project); M2 mixed model, random intercept per project, + depth/precip/year/platform;
M3 within-project (project-demeaned) OLS, only projects spanning >=2 degC; M4 = M2 + log10 GDP pc + basic sanitation (country).
Marine excluded: land-surface temperature is not the water temperature. Usage: python temperature_models.py <runs_qc_cov.parquet>"""
import sys, json, warnings, numpy as np, pandas as pd, statsmodels.formula.api as smf, statsmodels.api as sm
warnings.filterwarnings("ignore")
q = pd.read_parquet(sys.argv[1])
ENVS = ["human","gut_unspecified","animal_gut","sewage","soil","freshwater","sediment"]
d0 = q[q.env.isin(ENVS) & q.temp_c.notna() & (q.arg_load > 0)].copy()
d0["y"] = np.log10(d0.arg_load); d0["t10"] = d0.temp_c/10
d0["lbact"] = np.log10(d0.bact_frag); d0["lprec"] = np.log10(d0.precip_mm.clip(lower=1))
d0["yr_miss"] = d0.year.isna().astype(int); d0["yr"] = d0.year.fillna(d0.year.median()) - 2015
d0["illumina"] = (d0.instrument_platform=="ILLUMINA").astype(int)
d0["lgdp"] = np.log10(d0.gdp_pc_ppp); d0["proj"] = d0.project_accession
rows = []
def rec(env, model, res, term, n, ng, extra=None):
    b, se = res.params[term], res.bse[term]
    rows.append({"env":env,"model":model,"beta_per10C":b,"ci_lo":b-1.96*se,"ci_hi":b+1.96*se,"p":res.pvalues[term],
                 "fold_per10C":10**b,"n_runs":n,"n_projects":ng, **(extra or {})})
for e in ENVS:
    d = d0[d0.env==e]
    if d.proj.nunique() < 5: continue
    r1 = smf.ols("y ~ t10", d).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(d.proj)[0]})
    rec(e,"M1 naive",r1,"t10",len(d),d.proj.nunique())
    f2 = "y ~ t10 + lbact + lprec + yr + yr_miss" + (" + illumina" if d.illumina.nunique()>1 else "")
    try:
        r2 = smf.mixedlm(f2, d, groups=d.proj).fit(reml=True, method="lbfgs")
        rec(e,"M2 mixed (project RE)",r2,"t10",len(d),d.proj.nunique())
    except Exception as ex: print(e,"M2 failed",ex)
    rng = d.groupby("proj").temp_c.agg(lambda s: s.max()-s.min()); keep = rng[rng>=2].index
    dw = d[d.proj.isin(keep)].copy()
    if len(keep) >= 3:
        for c in ["y","t10","lbact"]: dw[c+"_w"] = dw[c] - dw.groupby("proj")[c].transform("mean")
        r3 = smf.ols("y_w ~ t10_w + lbact_w - 1", dw).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(dw.proj)[0]})
        rec(e,"M3 within-project",r3,"t10_w",len(dw),len(keep))
    if e in ("human","sewage","gut_unspecified"):
        d4 = d[d.lgdp.notna() & d.sanitation_basic_pct.notna()]
        if d4.country.nunique() >= 8:
            try:
                r4 = smf.mixedlm(f2+" + lgdp + sanitation_basic_pct", d4, groups=d4.proj).fit(reml=True, method="lbfgs")
                rec(e,"M4 mixed + GDP + sanitation",r4,"t10",len(d4),d4.proj.nunique(),
                    {"n_countries":int(d4.country.nunique()),"gdp_beta":r4.params["lgdp"],"gdp_p":r4.pvalues["lgdp"],
                     "san_beta_per10pct":10*r4.params["sanitation_basic_pct"],"san_p":r4.pvalues["sanitation_basic_pct"]})
            except Exception as ex: print(e,"M4 failed",ex)
res = pd.DataFrame(rows); res.to_csv("results/temperature_models.csv", index=False)
pd.set_option("display.width",200)
print(res[["env","model","beta_per10C","ci_lo","ci_hi","p","fold_per10C","n_runs","n_projects"]].round(3).to_string(index=False))
print(res[res.model.str.startswith("M4")][["env","n_countries","gdp_beta","gdp_p","san_beta_per10pct","san_p"]].round(3).to_string(index=False))
tr = d0.groupby("env").agg(t_min=("temp_c","min"),t_med=("temp_c","median"),t_max=("temp_c","max"),sites=("lat", lambda s: d0.loc[s.index,["lat","lon"]].drop_duplicates().shape[0])).round(1)
tr.to_csv("results/temperature_range_by_env.csv"); print(tr.to_string())
