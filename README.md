# Environmental resistome vs bacteriome: what predicts where a metagenome came from?

Computational-biology project on a global antimicrobial-resistance (ARG) metagenome collection
(ResFinder annotation of public ENA metagenomes; ~15k quality-filtered runs, 8 environments).
Full running log, methods, caveats and open items: `ENV_PROJECT_PLAN.md`.

## Main results (all in `results/`, figures in `figures/`)
- Temperature vs resistance load: no effect after handling over-sampled sewage (RQ2).
- Predicting environment from ARG genes: balanced accuracy 0.78 (random split), 0.67 (unseen studies), 0.60 (unseen continents).
- Bacterial genera predict environment better than ARGs (0.80 vs 0.67 on unseen studies); ARGs add ~0.00-0.01 on top. Holds with matched feature counts (416 vs 416).
- PERMANOVA: environment explains ~16-18% of variation in both resistome and bacteriome; platform <1%; ~80% unexplained.
- Resistome-bacteriome coupling: the apparent contrast between gut/sewage and soil/water is mostly a detection-depth (richness) artefact; see plan.
- Adjusted PERMANOVA (year as one term, dispersion test): year effect is tiny; environments also differ in sample spread (see plan).
- Bridge genes shared by host-gut and natural environments, plus a gene co-occurrence network.

## Reproducing
Raw tables and large processed files live outside the repo (`data/` is ignored). Scripts in `scripts/` run in this order:
`build_dataset` -> `join_covariates` -> `eda_figures` -> `temperature_models` / `sewage_robustness` -> `build_gene_matrix` -> `predict_environment` -> `gene_network` -> `build_genus_matrix` -> `taxonomy_control` / `taxonomy_matched` -> `coupling_robust` / `coupling_richness` -> `permanova`.
Python 3 with pandas, numpy, scipy, scikit-learn, lightgbm, statsmodels, networkx, matplotlib, shap.

## Caveats
Bacterial fragments come from rRNA hits (cross-environment load ratios are approximate); runs with zero ARG hits cannot be quality-filtered, so load results are among runs with at least one hit; co-occurrence does not imply physical linkage; no UAE-specific claims (almost no Gulf samples).
