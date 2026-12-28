# env-resistome-controlled-analysis

[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Source Data: CC BY 4.0](https://img.shields.io/badge/source%20data-CC%20BY%204.0-lightgrey.svg)](https://zenodo.org/records/7553776)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25728728.svg)](https://doi.org/10.5281/zenodo.25728728)

Code, result tables, and figures for **"Effects of Environmental Factors on Bacterial Resistomes, and the Potential of Bacterial and Resistome Profiles to Predict Environmental Conditions"** (Ahad Nadeem).

Using the curated DTU 214K-metagenome resistome resource (*PLoS Biology*, 2022), this study tests climate associations, habitat prediction across unseen studies and continents, resistome–bacteriome coupling, zero-ARG-hit non-detection, and ENA body-site recovery—with explicit controls designed to catch repeated-sampling inflation, taxonomy confounding, and detection-depth artefacts.

> **Important scope note.** All source data are publicly available under CC BY 4.0 (no raw data are redistributed). With only 7 raw runs from the UAE and 9 from Pakistan, no Gulf- or South Asia-specific biological claims are made.

## Findings at a glance

| Question | Result |
|---|---|
| Does local temperature drive sewage ARG load? | **No.** Naive run-level slope (1.59× per +10 °C, driven by 431 Danish runs) collapses at site level (**1.05×**, *p* = 0.64), country level (**1.04×**, *p* = 0.79), and without Denmark (**0.99×**, *p* = 0.93). |
| Does shipping distance explain the 2016 global pilot (`PRJEB13831`)? | **No.** Great-circle distance to Copenhagen is null (1.00×/1,000 km, *p* = 0.98) while temperature stays 1.38× (*p* = 0.008) at run level; collapsing to one point per country (*n* = 59) erases significance (**1.20×**, *p* = 0.20). |
| Do sampling-month temperature or WHO GLASS antibiotic use change the null? | **No for sewage** (monthly site-level **0.91×**, *p* = 0.37; AMU-adjusted **1.21×**, *p* = 0.11; AMU **1.22×**/+10 DDD, *p* = 0.085). One exploratory signal in sediment (monthly **1.76×**, *p* = 0.003, *n* = 99 sites). |
| Can ARGs predict environment on unseen studies/continents? | Yes, above chance (0.125): **0.779** random, **0.668** unseen projects, **0.605** unseen continents (LightGBM, 416 ARG families). |
| Do ARGs beat bacterial taxonomy? | **No.** A **feature-matched 416-genus model** outperforms ARGs on unseen projects (**0.788 vs. 0.668**) and across 4 hard natural habitats (**0.834 vs. 0.633**). Combining both adds +0.001 to +0.010. |
| Is resistome–bacteriome "decoupling" in nature real? | **Mostly an artefact of richness/detection depth.** Soil (25–49 genes: **0.638**) and freshwater (50+: **0.594**) match human (**0.576–0.664**) once richness is matched. |
| How much variation does environment explain (PERMANOVA)? | **15.9%** adjusted *R*² in *both* resistome and bacteriome (*p* = 0.002; platform 0.2%; ~80% study/site-specific). Dispersion also differs across habitats. |
| What drives the 93,123 zero-ARG-hit runs (43.9%)? | **Sequencing depth** (200–700× fewer raw reads; pseudo-*R*² **0.764** depth/platform alone, **0.852** with environment). |
| What is inside the generic `"Homo sapiens"` pool? | ENA recovery resolved **75.3%** of 32,975 QC runs (314 projects): **68.3% gut** (median load 134k), plus skin (3.5%), oral (2.8%), airway (0.5%), urine/blood (0.2%), and vaginal (0.1%). |

## Repository layout

```
scripts/     all Python analysis, API recovery, and figure-generation scripts
results/     verified summary JSON/CSV outputs and arg_network.graphml
figures/     full-resolution publication figures (fig1 to fig10)
ENV_PROJECT_PLAN.md   complete chronological research log, caveats, and literature checks
LICENSE               MIT license for code
```

## Reproduction order

Raw datasets (`metadata.tsv`, `ARG.tsv`, `diversity.tsv`, `ResFinder_anno.tsv`, `rRNA.tsv`), WorldClim rasters, and OWID CSVs live outside git (`data/` is ignored). Run scripts in `scripts/` in order:

1. **Core build & EDA:** `build_dataset.py` → `join_covariates.py` → `eda_figures.py`
2. **Climate & robustness:** `temperature_models.py` → `sewage_robustness.py` → `sewage_pilot_distance.py` → `climate_monthly_amu.py` → `fig_temperature.py`
3. **Prediction & network:** `build_gene_matrix.py` → `predict_environment.py` → `explain_environment.py` → `fig_prediction.py` → `gene_network.py` → `fig_network.py`
4. **Taxonomy & coupling controls:** `build_genus_matrix.py` → `taxonomy_control.py` → `taxonomy_matched.py` → `fig_taxonomy_control.py` → `coupling_robust.py` → `coupling_richness.py` → `fig_coupling.py`
5. **Variance, zero-hits & metadata:** `permanova.py` → `permanova_adjusted.py` → `zero_arg_analysis.py` → `recover_human_bodysite.py`

**Dependencies:** Python 3.12 with `pandas`, `numpy`, `scipy`, `scikit-learn`, `lightgbm`, `statsmodels`, `networkx`, `matplotlib`, `shap`, and `tifffile`.

## Source data & caveats

- **DTU 214K-metagenome resistome resource:** Martiny et al., *PLoS Biology* 2022;20(9):e3001792 (`doi:10.1371/journal.pbio.3001792`); data v3 downloaded from Zenodo `10.5281/zenodo.7553776` (paper cites `10.5281/zenodo.6919377`, CC BY 4.0).
- **Climate:** WorldClim v2.1 10-arcminute annual (`BIO1`, `BIO12`) and monthly (`tavg_01..12`) rasters.
- **Socioeconomic & AMU:** World Bank GDP (PPP), WHO/UNICEF JMP basic sanitation, and WHO GLASS human antibiotic consumption (2016–2023) via Our World in Data.
- **Caveats:** rRNA-based bacterial counts make cross-environment load ratios approximate; great-circle distance is a proxy for cold-chain transit time; WHO GLASS covers human consumption only (missing USA, China, India); co-occurrence edges do not prove physical plasmid linkage without assembly; dispersion differences complicate PERMANOVA *R*² interpretation.

## License

Code is released under the [MIT License](LICENSE). Source datasets remain under their original CC BY 4.0 licenses.
