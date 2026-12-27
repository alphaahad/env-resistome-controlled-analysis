"""Analyze zero-ARG-hit runs (~93k runs present in diversity.tsv with no ARG hits in ARG.tsv).

Usage: python zero_arg_analysis.py <runs_all.parquet>
"""
import sys, json, warnings, numpy as np, pandas as pd
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")

r = pd.read_parquet(sys.argv[1]).copy()
total_runs = int(len(r))
has_hits = int(r.has_arg_hits.sum())
in_div_zero = int((r.in_diversity & ~r.has_arg_hits).sum())
absent_both = int((~r.in_diversity & ~r.has_arg_hits).sum())

# Focus on runs present in diversity.tsv (where we know a run was processed and either had >=1 ARG hit or 0 hits)
d = r[r.in_diversity | r.has_arg_hits].copy()
d["zero_hit"] = (~d.has_arg_hits).astype(int)
d["log_raw"] = np.log10(d.raw_reads.clip(lower=1))
d["log_phyla"] = np.log10(d.phyla_frag.clip(lower=1))

# By environment
env_rows = []
for env, g in d.groupby("env"):
    hit = g[g.zero_hit == 0]
    zer = g[g.zero_hit == 1]
    env_rows.append({
        "env": env,
        "total_runs": int(len(g)),
        "arg_hit_runs": int(len(hit)),
        "zero_hit_runs": int(len(zer)),
        "zero_hit_pct": round(100.0 * len(zer) / len(g), 2),
        "n_projects": int(g.project_accession.nunique()),
        "median_raw_reads_hit": round(float(hit.raw_reads.median()), 0) if len(hit) and hit.raw_reads.notna().any() else None,
        "median_raw_reads_zero": round(float(zer.raw_reads.median()), 0) if len(zer) and zer.raw_reads.notna().any() else None,
        "median_phyla_hit": round(float(hit.phyla_frag.median()), 0) if len(hit) and hit.phyla_frag.notna().any() else None,
        "median_phyla_zero": round(float(zer.phyla_frag.median()), 0) if len(zer) and zer.phyla_frag.notna().any() else None,
    })
env_df = pd.DataFrame(env_rows).sort_values("zero_hit_pct", ascending=False)
env_df.to_csv("results/zero_arg_by_env.csv", index=False)

# By platform
plat_df = d.groupby(d.instrument_platform.fillna("MISSING")).agg(
    total=("zero_hit", "size"),
    zero_hits=("zero_hit", "sum"),
    zero_pct=("zero_hit", lambda s: round(100.0 * s.mean(), 2)),
    median_raw_reads=("raw_reads", "median"),
).sort_values("total", ascending=False)

# By continent
cont_df = d.groupby(d.continent.fillna("MISSING")).agg(
    total=("zero_hit", "size"),
    zero_hits=("zero_hit", "sum"),
    zero_pct=("zero_hit", lambda s: round(100.0 * s.mean(), 2)),
).sort_values("total", ascending=False)

# Logistic regression: P(zero_hit = 1) ~ env + log_raw + log_phyla + platform + continent
# Restrict to major envs (exclude 'other') and valid numeric covariates
main_envs = ["sewage", "human", "animal_gut", "gut_unspecified", "oral", "air_indoor", "soil", "freshwater", "sediment", "marine"]
m = d[d.env.isin(main_envs) & d.raw_reads.notna() & d.phyla_frag.notna() & (d.phyla_frag > 0) & (d.raw_reads > 0)].copy()
m["plat_illumina"] = (m.instrument_platform == "ILLUMINA").astype(int)

# Depth-only vs depth+env pseudo-R2
fit_depth = smf.logit("zero_hit ~ log_raw + log_phyla + plat_illumina", m).fit(disp=False, maxiter=100)
fit_full = smf.logit("zero_hit ~ C(env, Treatment('human')) + log_raw + log_phyla + plat_illumina", m).fit(
    disp=False, maxiter=100, cov_type="cluster", cov_kwds={"groups": pd.factorize(m.project_accession)[0]}
)

# Odds ratios from full model
odds = {}
for k in fit_full.params.index:
    if k == "Intercept":
        continue
    b, se = float(fit_full.params[k]), float(fit_full.bse[k])
    label = k.replace("C(env, Treatment('human'))[T.", "env:").rstrip("]")
    odds[label] = {
        "log_odds": round(b, 3),
        "odds_ratio": round(float(np.exp(np.clip(b, -20, 20))), 3),
        "ci95_or": [round(float(np.exp(np.clip(b - 1.96 * se, -20, 20))), 3),
                    round(float(np.exp(np.clip(b + 1.96 * se, -20, 20))), 3)],
        "p": float(f"{fit_full.pvalues[k]:.3g}"),
    }

# Also check if phyla_frag is missing more often in zero-hit runs
phyla_avail = {
    "hit_runs_phyla_present_pct": round(100.0 * d[d.zero_hit == 0].phyla_frag.notna().mean(), 2),
    "zero_runs_phyla_present_pct": round(100.0 * d[d.zero_hit == 1].phyla_frag.notna().mean(), 2),
    "hit_runs_raw_reads_present_pct": round(100.0 * d[d.zero_hit == 0].raw_reads.notna().mean(), 2),
    "zero_runs_raw_reads_present_pct": round(100.0 * d[d.zero_hit == 1].raw_reads.notna().mean(), 2),
}

# Check project-level concentration of zero-hit runs
proj_zero = d.groupby("project_accession").agg(n=("zero_hit", "size"), zero_pct=("zero_hit", "mean"))
projects_all_zero = int((proj_zero.zero_pct == 1.0).sum())
projects_no_zero = int((proj_zero.zero_pct == 0.0).sum())

out = {
    "counts": {
        "runs_total_metadata": total_runs,
        "runs_with_arg_hits": has_hits,
        "runs_zero_hit_in_diversity": in_div_zero,
        "runs_absent_from_both": absent_both,
        "analyzed_runs_in_div_or_arg": int(len(d)),
        "overall_zero_hit_pct": round(100.0 * d.zero_hit.mean(), 2),
    },
    "covariate_availability": phyla_avail,
    "project_level_zero_hits": {
        "total_projects": int(len(proj_zero)),
        "projects_100pct_zero_hit": projects_all_zero,
        "projects_0pct_zero_hit": projects_no_zero,
    },
    "by_platform": plat_df.head(6).to_dict(orient="index"),
    "by_continent": cont_df.to_dict(orient="index"),
    "logistic_model_summary": {
        "n_runs_modeled": int(len(m)),
        "n_projects_clustered": int(m.project_accession.nunique()),
        "reference_env": "human",
        "pseudo_r2_depth_only": round(float(fit_depth.prsquared), 4),
        "pseudo_r2_depth_plus_env": round(float(fit_full.prsquared), 4),
        "odds_ratios_for_zero_arg_hit": odds,
    },
}

json.dump(out, open("results/zero_arg_summary.json", "w"), indent=2)
print("=== BY ENV ===")
print(env_df.to_string(index=False))
print("\n=== SUMMARY JSON ===")
print(json.dumps(out, indent=2))
