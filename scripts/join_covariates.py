"""Join WorldClim BIO1 (annual mean temp, degC) and BIO12 (annual precip, mm) by coordinates, and World Bank
country covariates (GDP pc PPP, basic sanitation %, 2010-2019 mean). Usage: python join_covariates.py <data_dir>"""
import sys, json, numpy as np, pandas as pd, tifffile
D = sys.argv[1]
q = pd.read_parquet(f"{D}/processed/runs_qc.parquet")
def load(p):
    a = tifffile.imread(p).astype("float64"); assert a.shape == (1080, 2160), a.shape
    a[a < -1e30] = np.nan; return a
T, P = load(f"{D}/climate/wc2.1_10m_bio_1.tif"), load(f"{D}/climate/wc2.1_10m_bio_12.tif")
def sample(a, lat, lon, win=2):  # nearest cell; if ocean/NaN, mean of land cells within +-win cells (~37 km at 10')
    r = np.clip(((90 - lat) * 6).astype(int), 0, 1079); c = np.clip(((lon + 180) * 6).astype(int), 0, 2159)
    v = a[r, c]; miss = np.isnan(v)
    for i in np.where(miss)[0]:
        blk = a[max(r[i]-win,0):r[i]+win+1, max(c[i]-win,0):c[i]+win+1]
        if np.isfinite(blk).any(): v[i] = np.nanmean(blk)
    return v
has = q.lat.notna()
q.loc[has, "temp_c"] = sample(T, q.loc[has,"lat"].values, q.loc[has,"lon"].values)
q.loc[has, "precip_mm"] = sample(P, q.loc[has,"lat"].values, q.loc[has,"lon"].values)
# sanity: a few known places
chk = {"Copenhagen": (55.68, 12.57), "Delhi": (28.61, 77.21), "Abu Dhabi": (24.45, 54.38), "Oslo": (59.91, 10.75)}
sanity = {k: round(float(sample(T, np.array([v[0]]), np.array([v[1]]))[0]), 1) for k, v in chk.items()}

# Country covariates from Our World in Data copies (World Bank GDP pc PPP; WHO/UNICEF JMP basic sanitation), 2010-2019 mean.
# (api.worldbank.org sits behind a bot challenge, so OWID's republished CSVs are used.)
def owid(f, col):
    df = pd.read_csv(f"{D}/covariates/{f}.csv"); df = df[df.code.notna() & df.year.between(2010, 2019)]
    return df.groupby("entity")[col].mean()
cov = pd.concat([owid("gdp-per-capita-worldbank","ny_gdp_pcap_pp_kd").rename("gdp_pc_ppp"),
                 owid("share-using-at-least-basic-sanitation","san_basal__residence_total").rename("sanitation_basic_pct")], axis=1).reset_index().rename(columns={"entity":"name"})
alias = {"USA":"United States","Hong Kong S.A.R.":"Hong Kong","Viet Nam":"Vietnam","Czech Republic":"Czechia",
 "Democratic Republic of the Congo":"Democratic Republic of Congo","Republic of the Congo":"Congo","Cote d'Ivoire":"Cote d'Ivoire",
 "Macedonia":"North Macedonia","Swaziland":"Eswatini","Timor-Leste":"East Timor","The Gambia":"Gambia","Turkiye":"Turkey"}
q["wb_name"] = q.country.map(lambda c: alias.get(c, c))
q = q.merge(cov.rename(columns={"name":"wb_name"}), on="wb_name", how="left").set_axis(q.index)
unmatched = q[q.country.notna() & q.gdp_pc_ppp.isna()].country.value_counts().head(25).to_dict()
q.to_parquet(f"{D}/processed/runs_qc_cov.parquet")
out = {"runs": len(q), "with_temp": int(q.temp_c.notna().sum()), "with_gdp": int(q.gdp_pc_ppp.notna().sum()),
       "with_temp_by_env": q[q.temp_c.notna()].env.value_counts().to_dict(),
       "temp_sanity_degC": sanity, "unmatched_countries_top": unmatched}
json.dump(out, open("results/covariates_summary.json","w"), indent=1); print(json.dumps(out, indent=1))
