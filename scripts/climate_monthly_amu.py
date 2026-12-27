"""Test ARG load against (1) sampling-month WorldClim tavg vs annual mean temp, and
(2) country-level WHO GLASS antibiotic consumption (DDDs per 1,000 inhabitants per day, via OWID).

Usage: python climate_monthly_amu.py <data_dir>
"""
import sys, json, re, warnings, numpy as np, pandas as pd, tifffile
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
D = sys.argv[1]

# 1. Load filtered runs + collection_date month
q = pd.read_parquet(f"{D}/processed/runs_qc_cov.parquet").copy()
m = pd.read_csv(f"{D}/metadata.tsv", sep="\t", usecols=["run_accession", "collection_date"], low_memory=False)
q["collection_date"] = m.set_index("run_accession").reindex(q.index)["collection_date"].astype(str)
ym = q.collection_date.str.extract(r"^(199\d|20[0-2]\d)-(0[1-9]|1[0-2])")
q["sample_month"] = pd.to_numeric(ym[1], errors="coerce")

# 2. Load 12 monthly WorldClim tavg rasters
def load_tif(p):
    a = tifffile.imread(p).astype("float64")
    assert a.shape == (1080, 2160), a.shape
    a[a < -1e30] = np.nan
    return a

def sample_grid(a, lat, lon, win=2):
    r = np.clip(((90 - lat) * 6).astype(int), 0, 1079)
    c = np.clip(((lon + 180) * 6).astype(int), 0, 2159)
    v = a[r, c].copy()
    miss = np.isnan(v)
    for i in np.where(miss)[0]:
        blk = a[max(r[i] - win, 0):r[i] + win + 1, max(c[i] - win, 0):c[i] + win + 1]
        if np.isfinite(blk).any():
            v[i] = np.nanmean(blk)
    return v

tavg = {mm: load_tif(f"{D}/climate/tavg/wc2.1_10m_tavg_{mm:02d}.tif") for mm in range(1, 13)}
q["temp_month_c"] = np.nan
for mm in range(1, 13):
    idx = q.index[(q.sample_month == mm) & q.lat.notna()]
    if len(idx):
        q.loc[idx, "temp_month_c"] = sample_grid(tavg[mm], q.loc[idx, "lat"].values, q.loc[idx, "lon"].values)

# Sanity check
sanity = {}
for city, (la, lo) in [("Copenhagen", (55.68, 12.57)), ("Delhi", (28.61, 77.21)), ("Abu Dhabi", (24.45, 54.38))]:
    sanity[city] = {
        "jan_c": round(float(sample_grid(tavg[1], np.array([la]), np.array([lo]))[0]), 1),
        "jul_c": round(float(sample_grid(tavg[7], np.array([la]), np.array([lo]))[0]), 1),
    }

# 3. Load OWID WHO GLASS antibiotic consumption (DDDs / 1000 inhabitants / day)
amu_raw = pd.read_csv(f"{D}/covariates/antibiotic-consumption-rate.csv")
amu_col = [c for c in amu_raw.columns if "Defined daily doses" in c][0]
amu_country = amu_raw[amu_raw["Code"].notna()].groupby("Entity")[amu_col].mean().rename("amu_ddd")
amu_years = f"{int(amu_raw.Year.min())}-{int(amu_raw.Year.max())}"
amu_n_countries_total = int(amu_country.notna().sum())

q = q.merge(amu_country.reset_index().rename(columns={"Entity": "wb_name"}), on="wb_name", how="left").set_axis(q.index)

q["y"] = np.log10(q.arg_load.where(q.arg_load > 0))
q["t10_ann"] = q.temp_c / 10.0
q["t10_mon"] = q.temp_month_c / 10.0
q["lbact"] = np.log10(q.bact_frag.where(q.bact_frag > 0))
q["lgdp"] = np.log10(q.gdp_pc_ppp.where(q.gdp_pc_ppp > 0))
q["san"] = q.sanitation_basic_pct
q["site"] = q.lat.round(2).astype(str) + "," + q.lon.round(2).astype(str)

def fit_coef(df, formula, term, cluster=None):
    try:
        if cluster is not None and df[cluster].nunique() >= 5:
            res = smf.ols(formula, df).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df[cluster])[0]})
        else:
            res = smf.ols(formula, df).fit(cov_type="HC3")
        b, se = float(res.params[term]), float(res.bse[term])
        return {
            "n": int(res.nobs),
            "beta": round(b, 4),
            "ci95": [round(b - 1.96 * se, 4), round(b + 1.96 * se, 4)],
            "fold_change": round(float(10 ** b), 3),
            "p": float(f"{res.pvalues[term]:.3g}"),
        }
    except Exception as e:
        return {"error": str(e), "n": int(len(df))}

# 4. Coverage summary
coverage = {
    "total_runs": int(len(q)),
    "with_annual_temp": int(q.temp_c.notna().sum()),
    "with_monthly_temp": int(q.temp_month_c.notna().sum()),
    "with_amu_ddd": int(q.amu_ddd.notna().sum()),
    "amu_countries_total_in_owid": amu_n_countries_total,
    "amu_years_in_owid": amu_years,
    "amu_countries_matched_in_data": int(q[q.amu_ddd.notna()].country.nunique()),
    "amu_runs_by_env": q[q.amu_ddd.notna()].env.value_counts().head(10).to_dict(),
    "monthly_temp_runs_by_env": q[q.temp_month_c.notna()].env.value_counts().head(10).to_dict(),
}

# 5. Test A: Sampling-month temp vs Annual temp (exact same matched subset!)
monthly_vs_annual = {}
for env in ["sewage", "human", "soil", "freshwater", "sediment", "animal_gut"]:
    d = q[(q.env == env) & q.y.notna() & q.t10_ann.notna() & q.t10_mon.notna() & q.lbact.notna()].copy()
    if len(d) < 30:
        continue
    # Naive run-level
    naive_ann = fit_coef(d, "y ~ t10_ann + lbact", "t10_ann", cluster="project_accession")
    naive_mon = fit_coef(d, "y ~ t10_mon + lbact", "t10_mon", cluster="project_accession")
    # Within-project demeaned (exact fixed effects, fast!)
    dc = d.copy()
    for col in ["y", "t10_ann", "t10_mon", "lbact"]:
        dc[col] = dc[col] - dc.groupby("project_accession")[col].transform("mean")
    fe_ann = fit_coef(dc, "y ~ t10_ann + lbact - 1", "t10_ann", cluster="project_accession")
    fe_mon = fit_coef(dc, "y ~ t10_mon + lbact - 1", "t10_mon", cluster="project_accession")
    # Site-level (mean per site, adjusted for GDP + sanitation where available)
    s = d.groupby("site").agg(
        y=("y", "mean"), t10_ann=("t10_ann", "mean"), t10_mon=("t10_mon", "mean"),
        lbact=("lbact", "mean"), lgdp=("lgdp", "first"), san=("san", "first"), country=("country", "first")
    ).dropna()
    site_ann = fit_coef(s, "y ~ t10_ann + lbact + lgdp + san", "t10_ann", cluster="country") if len(s) >= 20 else None
    site_mon = fit_coef(s, "y ~ t10_mon + lbact + lgdp + san", "t10_mon", cluster="country") if len(s) >= 20 else None
    monthly_vs_annual[env] = {
        "n_runs": int(len(d)),
        "n_projects": int(d.project_accession.nunique()),
        "n_sites_cov": int(len(s)),
        "run_clusterProj_annual": naive_ann,
        "run_clusterProj_monthly": naive_mon,
        "within_project_FE_annual": fe_ann,
        "within_project_FE_monthly": fe_mon,
        "site_level_adj_annual": site_ann,
        "site_level_adj_monthly": site_mon,
    }

# Extra check: sewage no-Denmark & country-level & PRJEB13831 with monthly temp
sew = q[(q.env == "sewage") & q.y.notna() & q.t10_ann.notna() & q.t10_mon.notna() & q.lbact.notna() & q.lgdp.notna() & q.san.notna()].copy()
ss = sew.groupby("site").agg(
    y=("y", "mean"), t10_ann=("t10_ann", "mean"), t10_mon=("t10_mon", "mean"),
    lbact=("lbact", "mean"), lgdp=("lgdp", "first"), san=("san", "first"), country=("country", "first")
).dropna()
sc = ss.groupby("country").mean(numeric_only=True).reset_index()
gp = sew[sew.project_accession == "PRJEB13831"].copy()
gpc = gp.groupby("country").agg(
    y=("y", "mean"), t10_ann=("t10_ann", "mean"), t10_mon=("t10_mon", "mean"),
    lbact=("lbact", "mean"), lgdp=("lgdp", "first"), san=("san", "first")
).reset_index()

sewage_monthly_checks = {
    "site_noDenmark_annual": fit_coef(ss[ss.country != "Denmark"], "y ~ t10_ann + lbact + lgdp + san", "t10_ann", cluster="country"),
    "site_noDenmark_monthly": fit_coef(ss[ss.country != "Denmark"], "y ~ t10_mon + lbact + lgdp + san", "t10_mon", cluster="country"),
    "country_level_annual": fit_coef(sc, "y ~ t10_ann + lbact + lgdp + san", "t10_ann"),
    "country_level_monthly": fit_coef(sc, "y ~ t10_mon + lbact + lgdp + san", "t10_mon"),
    "PRJEB13831_runs_annual": fit_coef(gp, "y ~ t10_ann + lbact + lgdp + san", "t10_ann", cluster="country"),
    "PRJEB13831_runs_monthly": fit_coef(gp, "y ~ t10_mon + lbact + lgdp + san", "t10_mon", cluster="country"),
    "PRJEB13831_countries_annual": fit_coef(gpc, "y ~ t10_ann + lbact + lgdp + san", "t10_ann"),
    "PRJEB13831_countries_monthly": fit_coef(gpc, "y ~ t10_mon + lbact + lgdp + san", "t10_mon"),
}

# 6. Test B: WHO GLASS antibiotic consumption (amu_ddd) adjustment
amu_models = {}
for env in ["sewage", "human", "soil"]:
    da = q[(q.env == env) & q.y.notna() & q.t10_ann.notna() & q.amu_ddd.notna() & q.lbact.notna() & q.lgdp.notna() & q.san.notna()].copy()
    if len(da) < 20 or da.country.nunique() < 8:
        amu_models[env] = {"n_runs": int(len(da)), "n_countries": int(da.country.nunique()), "note": "too few countries for regression"}
        continue
    da["amu10"] = da.amu_ddd / 10.0  # per +10 DDD/1000/day
    sa = da.groupby("site").agg(
        y=("y", "mean"), t10_ann=("t10_ann", "mean"), amu10=("amu10", "first"),
        lbact=("lbact", "mean"), lgdp=("lgdp", "first"), san=("san", "first"), country=("country", "first")
    ).dropna()
    ca = sa.groupby("country").mean(numeric_only=True).reset_index()
    amu_models[env] = {
        "n_runs": int(len(da)),
        "n_sites": int(len(sa)),
        "n_countries": int(len(ca)),
        "countries": sorted(da.country.dropna().unique().tolist()),
        "site_temp_without_amu": fit_coef(sa, "y ~ t10_ann + lbact + lgdp + san", "t10_ann", cluster="country"),
        "site_temp_with_amu": fit_coef(sa, "y ~ t10_ann + amu10 + lbact + lgdp + san", "t10_ann", cluster="country"),
        "site_amu_effect_per10DDD": fit_coef(sa, "y ~ t10_ann + amu10 + lbact + lgdp + san", "amu10", cluster="country"),
        "country_temp_without_amu": fit_coef(ca, "y ~ t10_ann + lbact + lgdp + san", "t10_ann") if len(ca) >= 12 else None,
        "country_temp_with_amu": fit_coef(ca, "y ~ t10_ann + amu10 + lbact + lgdp + san", "t10_ann") if len(ca) >= 12 else None,
        "country_amu_effect_per10DDD": fit_coef(ca, "y ~ t10_ann + amu10 + lbact + lgdp + san", "amu10") if len(ca) >= 12 else None,
    }

out = {
    "monthly_temp_sanity_degC": sanity,
    "coverage": coverage,
    "monthly_vs_annual_by_env": monthly_vs_annual,
    "sewage_monthly_checks": sewage_monthly_checks,
    "amu_adjustment_models": amu_models,
}

json.dump(out, open("results/climate_monthly_amu.json", "w"), indent=2)
print(json.dumps(out, indent=2))
