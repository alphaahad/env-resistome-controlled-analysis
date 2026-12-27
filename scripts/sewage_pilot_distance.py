"""Test whether the 2016 global sewage pilot (PRJEB13831) temperature association is confounded by shipping distance to Denmark (DTU / Copenhagen).

Usage: python sewage_pilot_distance.py <runs_qc_cov.parquet>
"""
import sys, json, warnings, numpy as np, pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor

warnings.filterwarnings("ignore")

CPH_LAT, CPH_LON = 55.6761, 12.5683  # Copenhagen / DTU area, Denmark

def haversine_km(lat1, lon1, lat2, lon2):
    r = 6371.0
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dp, dl = np.radians(lat2 - lat1), np.radians(lon2 - lon1)
    a = np.sin(dp / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * r * np.arcsin(np.sqrt(np.clip(a, 0, 1)))

q = pd.read_parquet(sys.argv[1])
g = q[(q.env == "sewage") & (q.project_accession == "PRJEB13831") & q.temp_c.notna() & (q.arg_load > 0)].copy()
g["y"] = np.log10(g.arg_load)
g["t10"] = g.temp_c / 10.0
g["lbact"] = np.log10(g.bact_frag)
g["lgdp"] = np.log10(g.gdp_pc_ppp)
g["san"] = g.sanitation_basic_pct
g["dist_km"] = haversine_km(g.lat.values, g.lon.values, CPH_LAT, CPH_LON)
g["dist_1000km"] = g.dist_km / 1000.0
g["ldist"] = np.log10(g.dist_km + 1.0)
g = g.dropna(subset=["lgdp", "san", "dist_km"]).copy()

def fit(df, formula, groups="country"):
    res = smf.ols(formula, df).fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(df[groups])[0]})
    terms = {}
    for k in res.params.index:
        if k == "Intercept":
            continue
        b, se = float(res.params[k]), float(res.bse[k])
        terms[k] = {
            "beta": round(b, 4),
            "ci95": [round(b - 1.96 * se, 4), round(b + 1.96 * se, 4)],
            "fold_change": round(float(10 ** b), 3),
            "p": float(f"{res.pvalues[k]:.3g}"),
        }
    return {"n": int(res.nobs), "r2": round(float(res.rsquared), 4), "adj_r2": round(float(res.rsquared_adj), 4), "terms": terms}

# Collinearity check between t10 and distance
r_temp_dist = float(g[["temp_c", "dist_km"]].corr().iloc[0, 1])
r_temp_ldist = float(g[["temp_c", "ldist"]].corr().iloc[0, 1])
r_dist_gdp = float(g[["dist_km", "lgdp"]].corr().iloc[0, 1])
r_temp_gdp = float(g[["temp_c", "lgdp"]].corr().iloc[0, 1])
r_temp_san = float(g[["temp_c", "san"]].corr().iloc[0, 1])

X_vif = g[["t10", "dist_1000km", "lbact", "lgdp", "san"]].assign(const=1.0)
vifs = {col: round(float(variance_inflation_factor(X_vif.values, i)), 2) for i, col in enumerate(X_vif.columns) if col != "const"}

# Country-level collapse (1 row per country)
c = g.groupby("country").agg(
    y=("y", "mean"), t10=("t10", "mean"), lbact=("lbact", "mean"),
    lgdp=("lgdp", "first"), san=("san", "first"),
    dist_km=("dist_km", "mean"), dist_1000km=("dist_1000km", "mean"), ldist=("ldist", "mean"),
).reset_index()

out = {
    "project": "PRJEB13831",
    "reference_point": "Copenhagen, Denmark (55.6761N, 12.5683E)",
    "n_runs": int(len(g)),
    "n_countries": int(g.country.nunique()),
    "dist_km_quantiles": {str(k): round(float(v), 1) for k, v in g.dist_km.quantile([0, 0.25, 0.5, 0.75, 1.0]).items()},
    "temp_c_quantiles": {str(k): round(float(v), 1) for k, v in g.temp_c.quantile([0, 0.25, 0.5, 0.75, 1.0]).items()},
    "correlations": {
        "temp_vs_dist_km": round(r_temp_dist, 3),
        "temp_vs_log10_dist": round(r_temp_ldist, 3),
        "dist_vs_log10_gdp": round(r_dist_gdp, 3),
        "temp_vs_log10_gdp": round(r_temp_gdp, 3),
        "temp_vs_sanitation": round(r_temp_san, 3),
    },
    "vif_joint_model_runs": vifs,
    "run_level_models_clusterCountry": {
        "baseline_temp_only": fit(g, "y ~ t10 + lbact + lgdp + san"),
        "distance_linear_only": fit(g, "y ~ dist_1000km + lbact + lgdp + san"),
        "distance_log_only": fit(g, "y ~ ldist + lbact + lgdp + san"),
        "joint_temp_plus_dist_linear": fit(g, "y ~ t10 + dist_1000km + lbact + lgdp + san"),
        "joint_temp_plus_dist_log": fit(g, "y ~ t10 + ldist + lbact + lgdp + san"),
    },
    "country_level_models_HC3": {},
}

for name, formula in [
    ("baseline_temp_only", "y ~ t10 + lbact + lgdp + san"),
    ("distance_linear_only", "y ~ dist_1000km + lbact + lgdp + san"),
    ("distance_log_only", "y ~ ldist + lbact + lgdp + san"),
    ("joint_temp_plus_dist_linear", "y ~ t10 + dist_1000km + lbact + lgdp + san"),
    ("joint_temp_plus_dist_log", "y ~ t10 + ldist + lbact + lgdp + san"),
]:
    res = smf.ols(formula, c).fit(cov_type="HC3")
    terms = {}
    for k in res.params.index:
        if k == "Intercept":
            continue
        b, se = float(res.params[k]), float(res.bse[k])
        terms[k] = {
            "beta": round(b, 4),
            "ci95": [round(b - 1.96 * se, 4), round(b + 1.96 * se, 4)],
            "fold_change": round(float(10 ** b), 3),
            "p": float(f"{res.pvalues[k]:.3g}"),
        }
    out["country_level_models_HC3"][name] = {"n": int(res.nobs), "r2": round(float(res.rsquared), 4), "adj_r2": round(float(res.rsquared_adj), 4), "terms": terms}

json.dump(out, open("results/sewage_pilot_distance.json", "w"), indent=2)
print(json.dumps(out, indent=2))
