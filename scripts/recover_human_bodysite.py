"""Recover body-site annotations for generic 'Homo sapiens' runs (314 QC-filtered projects)
using the ENA Portal API (study-level batch queries).

Usage: python recover_human_bodysite.py <runs_qc_cov.parquet>
"""
import sys, json, re, time, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd

q = pd.read_parquet(sys.argv[1])
hg = q[q.host.fillna("").str.lower().str.strip() == "homo sapiens"].copy()
projects = sorted(hg.project_accession.dropna().unique().tolist())
print(f"Target: {len(hg)} QC runs across {len(projects)} projects", flush=True)

FIELDS = "run_accession,study_accession,sample_title,experiment_title,library_name,description,isolation_source,sample_alias"

def fetch_project(proj):
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/search?"
        + urllib.parse.urlencode({
            "result": "read_run",
            "query": f"study_accession={proj}",
            "fields": FIELDS,
            "format": "tsv",
            "limit": "0",
        })
    )
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "MBZUAI-Resistome-Research/1.0"})
            with urllib.request.urlopen(req, timeout=25) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            lines = txt.strip().splitlines()
            if len(lines) <= 1:
                return (proj, [])
            hdr = lines[0].split("\t")
            rows = []
            for ln in lines[1:]:
                parts = ln.split("\t")
                if len(parts) < len(hdr):
                    parts += [""] * (len(hdr) - len(parts))
                rows.append(dict(zip(hdr, parts)))
            return (proj, rows)
        except Exception:
            time.sleep(1.5 * (attempt + 1))
    return (proj, None)

all_rows = []
failed = []
done = 0
t0 = time.time()
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = {ex.submit(fetch_project, p): p for p in projects}
    for fut in as_completed(futs):
        proj, rows = fut.result()
        done += 1
        if rows is None:
            failed.append(proj)
        else:
            all_rows.extend(rows)
        if done % 50 == 0 or done == len(projects):
            print(f"  {done}/{len(projects)} projects fetched ({len(all_rows)} rows, {len(failed)} failed, {time.time()-t0:.1f}s)", flush=True)

meta = pd.DataFrame(all_rows)
if len(meta):
    meta = meta.drop_duplicates(subset=["run_accession"]).set_index("run_accession")
    # Keep only our QC runs
    matched = hg.join(meta.drop(columns=["study_accession"], errors="ignore"), how="left")
else:
    matched = hg.copy()

# Classify body site from combined text fields
text_cols = [c for c in ["sample_title", "experiment_title", "library_name", "description", "isolation_source", "sample_alias"] if c in matched.columns]
txt = matched[text_cols].fillna("").agg(" | ".join, axis=1).str.lower()

# Ordered rules (most specific / non-gut checked carefully)
rules = [
    ("human_gut", r"\b(stool|feces|faeces|fecal|faecal|gut|colon|rectal|rectum|intestin\w*|bowel|cecal|ileum|meconium|diarrh\w*|microbiome.*gut|fecal\w*|stool\w*)\b"),
    ("human_oral", r"\b(oral|saliva|salivary|tongue|gingiva\w*|plaque|buccal|dental|tooth|teeth|mouth|subgingival|supragingival|palate|throat|pharyn\w*|tonsil\w*|periodont\w*)\b"),
    ("human_skin", r"\b(skin|armpit|axilla|forearm|scalp|hand|palm|finger|elbow|cheek|forehead|retroauricular|acne|cutaneous|epiderm\w*|sebaceous|sweat|nares?)\b"),
    ("human_vaginal", r"\b(vagin\w*|cervic\w*|endometr\w*|vulv\w*)\b"),
    ("human_airway", r"\b(sputum|lung|pulmonary|bronch\w*|airway|nasal|nasopharyn\w*|oropharyn\w*|nose|trachea|sinus|bal\b|respiratory|covid|throat swab)\b"),
    ("human_urine_blood", r"\b(urine|urinary|bladder|blood|serum|plasma|breast milk|human milk|milk)\b"),
]

# Also check multi-hit vs single-hit cleanly
site = pd.Series("unresolved", index=matched.index)
for name, pat in reversed(rules):
    site[txt.str.contains(pat, regex=True)] = name

# Re-tag exact gut terms higher priority only if clearly stool/feces
matched["recovered_site"] = site
matched["ena_found"] = matched.get("sample_title", pd.Series("", index=matched.index)).notna() if "sample_title" in matched.columns else False

counts = matched["recovered_site"].value_counts().to_dict()
pcts = {k: round(100.0 * v / len(matched), 2) for k, v in counts.items()}

# Median ARG load & richness by recovered site
stats = {}
for s, g in matched.groupby("recovered_site"):
    stats[s] = {
        "n_runs": int(len(g)),
        "pct": round(100.0 * len(g) / len(matched), 2),
        "n_projects": int(g.project_accession.nunique()),
        "median_arg_load": round(float(g.arg_load.median()), 1) if g.arg_load.notna().any() else None,
        "median_arg_richness": round(float(g.arg_richness.median()), 1) if g.arg_richness.notna().any() else None,
    }

# Save per-run mapping (small CSV) & summary JSON
matched[["project_accession", "recovered_site", "ena_found", "arg_load", "arg_richness"]].to_csv(
    "results/human_bodysite_recovered.csv"
)
out = {
    "target_qc_runs": int(len(hg)),
    "target_projects": int(len(projects)),
    "failed_projects": int(len(failed)),
    "failed_project_ids": failed[:20],
    "ena_matched_runs": int(matched["ena_found"].sum()),
    "resolved_runs": int((matched["recovered_site"] != "unresolved").sum()),
    "resolved_pct": round(100.0 * (matched["recovered_site"] != "unresolved").mean(), 2),
    "by_recovered_site": stats,
}
json.dump(out, open("results/human_bodysite_summary.json", "w"), indent=2)
print(json.dumps(out, indent=2))
