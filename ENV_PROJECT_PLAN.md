# Second project: environment × computational biology (MBZUAI MSc application)

Written 2026-11-24. This plan sits beside the CGM preprint. It does not replace it.

## The two people this has to fit

**Prof. Jawed Ahmed (Jamia Hamdard, CSE, recommender).** His MECS author bio lists Bioinformatics, Machine Learning and Data Science as his main interests. He teaches PG Computer Science *and Bioinformatics*. His two visible 2026 papers are on security (federated learning for healthcare IoT, cloud threat detection). I found nothing environmental under his name. That fits what you said: the environment link is real but light. **So the project should be bioinformatics + ML first, with an environmental question on top.** He can then write truthfully that it sits in his area. Jamia Hamdard is also strongly pharmacy-oriented, so an antibiotic-resistance topic is easy for him to vouch for.

**MBZUAI Biological and Life Sciences Division.** It lists **"Microbiome and Environmental Health Genomics"** as a research area: "harness metagenomics to decode host-microbiome interactions, environmental exposures, and their roles in disease." The people this touches:
- **Beltrame**: lists that area. Co-authored the "adaptive health" framework with Segal.
- **Segal (dean)**: microbiome and HPP, which collects microbiome data in the UAE.
- **Igor Jurisica (affiliated)**: led metagenomics and microbiome data science at the DOE Joint Genome Institute.
- **Pržulj**: networks (the gene-sharing network angle below).
- **Epidemiology & Infectious Diseases department** (one of the three departments behind the new MSc): AMR surveillance is core to it.

I found no climate-specific faculty. Climate enters as an *exposure*, not as the field.

## Options (1-5, 5 best)

| | A. Environmental resistome (AMR) | B. Lifestyle/urbanisation and gut microbiome | C. Wastewater surveillance forecasting | D. Air pollution and DNA methylation |
|---|---|---|---|---|
| Environment depth | 5 (sewage, soil, water + temperature) | 3 (lifestyle as exposure) | 4 | 5 |
| Comp-bio depth | 5 (metagenomics, ARGs, taxa) | 4 | 2 (concentrations, not sequences) | 4 |
| MBZUAI fit | 5 (env. health genomics, microbiome, epi/ID) | 4 (Segal, HPP) | 3 (epi only) | 3 (epigenetics: Beltrame/Segal) |
| Fits Jawed Ahmed | 5 (bioinformatics + ML, pharmacy link) | 4 | 3 | 3 |
| Data certainty | 4 (verified CC BY tables; metadata fields still to check) | 5 (curatedMetagenomicData) | 5 (CDC NWSS) | 1 (no clean public GEO set found) |
| Laptop fit | 5 (ARG table 445 MB) | 5 | 5 | 3 |
| Novelty | 4 | 2 (crowded) | 2 | 3 |
| **Overall** | **4.7** | 3.7 | 3.3 | 2.6 |

**Recommendation: A.** B is the fallback. Dropped: C (weak biology), D (no reliable open data). I also rejected "heat × glucose" reusing CGMacros: it has no location or weather data.

## Plan A: Does the environment shape the resistome, and does that hold up in places the model never saw?

### Plain-language background
- **Antimicrobial resistance (AMR):** bacteria that survive antibiotics. Resistance travels on **antibiotic resistance genes (ARGs)**, which bacteria can share.
- **Resistome:** every ARG in a sample. **Metagenome:** all the DNA sequenced from a sample (sewage, soil, gut) without growing anything in a lab.
- **Why sewage matters:** a city's sewage is a pooled sample of its people. Munk et al. (2022) sequenced sewage from 243 cities in 101 countries. They found world region explained 16.2% of resistome variation, and the bacteria present tracked the resistome closely (association 0.871 between bacteriome and resistome (Munk 2022; check Methods wording before calling it Procrustes)). They also note under-sampling of low- and middle-income countries and "unobserved conditions at sampling sites."
- **Climate link:** MacFadden et al. (2018, *Nature Climate Change* 8:510-514, doi 10.1038/s41558-018-0161-6) reported, across 41 US states (2013-2015), that a 10 °C rise in local temperature was associated with a 4.2% relative increase in resistance (E. coli, adjusted; K. pneumoniae 2.2%, S. aureus 2.7% not significant). Ecologic design; the authors do not claim causality. Whether this shows up in environmental metagenomes is an open question.

### Data (open, CC BY 4.0)
- **Martiny, Munk, Brinch, Aarestrup, Petersen (DTU): "A curated data resource of 214K metagenomes for characterization of the global resistome."** Zenodo, DOI 10.5281/zenodo.7553776. Paper: Martiny et al., PLoS Biology 2022;20(9):e3001792, doi 10.1371/journal.pbio.3001792 ("...global *antimicrobial* resistome"; 214,095 sequencing runs from 146,732 samples, 6,307 projects). Cite the paper's own Zenodo DOI 10.5281/zenodo.6919377; 7553776 is a later version (v3, Jan 2023 correction).
  - `metadata.tsv` 37 MB, `ARG.tsv` 445 MB (ARG read counts), `diversity.tsv` 32 MB, `ResFinder_anno.tsv` 0.8 MB (gene → drug class). `rRNA` is 6.4 GB (genus counts). Load it only if needed, onto the 1 TB HDD.
- **Covariates (country/site level, all public):** temperature from ERA5 or WorldClim; World Bank WDI (GDP, health spending); WHO/UNICEF JMP sanitation coverage; antibiotic consumption (WHO GLASS-AMC or the IHME/GRAM antibiotic-use estimates).
- **Clinical check (optional):** IHME GRAM AMR burden estimates, to test whether sewage resistome tracks clinical resistance by country.

**Day-1 go/no-go (one hour):** download `metadata.tsv` only and confirm it has (1) a sample/environment type that separates sewage, human gut, soil and water; (2) country and/or lat-lon; (3) collection date; (4) enough sewage samples, including India and the Middle East. If location is missing for most samples, switch to **Option B** (no other changes needed).

### Day-1 check result (2026-11-24): GO, with a revised headline
Ran `scripts/check_metadata.py` and `scripts/check_sewage.py` on `data/metadata.tsv` (214,022 runs, 146,661 samples, 6,307 projects).
- **Fields present:** country (73% of runs), lat/lon in `location` as text like "38.99 N 77.10 W" (61%), collection date (70%; needs cleaning: `0000-00-00`, year 2276). Environment comes from the `host` column (ENA scientific name, e.g. "soil metagenome").
- **Per environment:** human gut ("gut metagenome" 10.7k + "Homo sapiens" 95k), marine/freshwater 37.5k (98% with location, 28.9k with location and a valid date), soil 6.8k (92% located), sewage/wastewater **only 1,726 runs** in 69 countries, 635 of them Denmark.
- **The 2022 global sewage study (757 samples, 101 countries) is NOT in this resource.** Only its 2016 pilot is (PRJEB13831: 233 runs, 62 countries, about one time point per country). Processing the 2022 raw reads is not realistic on the laptop.
- **"Homo sapiens" runs do not say the body site** (gut vs skin vs oral). Use the explicit "gut metagenome" runs, or pull body site from the ENA sample attributes later.
- **Gulf and South Asia are nearly absent:** UAE 7 runs, Qatar 2, Pakistan 9, India 1,608 (mostly chicken and human). There is no basis for any UAE-specific finding. Instead, show the gap itself as a figure. It is a direct argument for the regional cohorts MBZUAI is building.

**What changes:** RQ1 (environment type) is fully supported. For RQ2, the temperature question moves from "global sewage" to **human gut at country level plus soil and water at site level** (where the coordinates are good). The 2016 sewage pilot becomes a small country-level check, not the headline. Hendriksen et al. 2019 already modelled that pilot against World Bank data, so only the temperature addition is new. RQ3 stays (leave-region-out), and RQ4 is unchanged.

### Days 2-3 done (2026-11-24): dataset built, first figures
Data on `D:\MBZUAI_data\resistome\` (raw tables + `processed/runs_all.parquet`, `processed/runs_qc.parquet`). Code: `scripts/build_dataset.py`, `scripts/eda_figures.py`. Numbers: `results/build_summary.json`, `results/eda_summary.json`, `results/load_by_env.csv`, `results/class_share_by_env.csv`. Figures: `figures/fig1_sampling_map.png`, `fig2_pca_env.png`, `fig3_class_heatmap_load.png`.

**Decisions made (by Claude, open to change):**
- **Normalisation:** ARG load = aligned fragments ÷ gene length (kb) ÷ bacterial fragments (millions), summed per run. This is the Munk/Martiny "FPKM" convention.
- **Quality filter:** keep runs with ≥ 10,000 bacterial fragments. That leaves 65,848 runs from 4,311 projects, of which 50,101 runs fall into the 9 environment groups used.
- **Zero-hit runs (93,123):** these runs had no ARG hits, and the tables don't give their bacterial fragment count, so they can't be quality-filtered. **Load results are therefore "among runs with at least one ARG detected".** Treat detection as a separate outcome later.
- **Environment groups** come from regex rules on the ENA `host` field (see the script). "Homo sapiens" is kept as `human` with body site unknown. "gut metagenome" without a host is kept as `gut_unspecified`. Ancient DNA, isolates and plants go to `other` and are excluded.
- **Genes with more than one drug class** (136 of 3,093) count toward each of their classes. Total load is computed at gene level, so it is not double-counted.

**First results (descriptive, not yet modelled):**
- **Load differs by about 100× between host-associated and free-living samples.** Median load is about 125k for human, 131k for sewage and 348k for animal gut, against about 600 for marine, 1.3k for freshwater and 1.5k for soil. Indoor air sits in between at about 50k. Sewage has the highest median ARG richness (152 genes, against 43 for human).
- **Each environment has its own drug-class signature.** Tetracycline dominates human (36%) and animal gut (42%). Sewage is mixed, led by macrolide (24%). Beta-lactam leads marine (41%) and freshwater (32%), and aminoglycoside leads soil (34%) and sediment (35%).
- **PCA (balanced subsample) separates host-associated from environmental samples along PC1 (23.3%).** Streaks of points from single projects (e.g. ocean transects) show strong project effects. This confirms that models must be grouped by project.
- **Regional gap:** only 130 quality-filtered runs fall in the Arabian Peninsula/Gulf box (89 marine, 16 sewage, 15 soil, 10 air) and 409 in the South Asia box (297 human).

**Caveat for the write-up:** bacterial fragments are counted from rRNA hits, so differences in rRNA copy number and community makeup between environments affect the normalisation. Cross-environment load ratios are approximate. Within-environment comparisons (e.g. temperature in soil) are safer.

### RQ2 done (2026-11-25): temperature. No robust association
Code: `scripts/join_covariates.py`, `scripts/temperature_models.py`, `scripts/sewage_robustness.py`, `scripts/fig_temperature.py`. Numbers: `results/covariates_summary.json`, `results/temperature_models.csv`, `results/sewage_robustness.json`, `results/sewage_site_level.csv`, `results/temperature_range_by_env.csv`. Figure: `figures/fig4_temperature.png`.

**Inputs:**
- **Temperature and rainfall:** WorldClim 2.1 BIO1 (annual mean temperature) and BIO12 (annual precipitation) at 10′ resolution, sampled at each run's coordinates. Coastal points use the mean of land cells within about 37 km. Spot checks: Copenhagen 8.4 °C, Delhi 25.1 °C, Abu Dhabi 27.5 °C.
- **Country covariates:** GDP per capita (PPP, World Bank) and basic sanitation coverage (WHO/UNICEF JMP), averaged over 2010-2019. These come from Our World in Data's republished CSVs, because api.worldbank.org sits behind a bot challenge.
- **Marine samples are excluded:** land temperature is not water temperature.
- **Antibiotic-use data is not added yet.**

**Results** (fold change in ARG load per +10 °C, 95% CI):
- **Run-level mixed models (M2) suggest positive links.** Sewage 1.59× (1.45-1.75), human 1.36× (1.19-1.55), soil 1.17× (1.03-1.33).
- **These do not survive stricter checks:**
  - Human: 1.04× within projects (0.55-1.95).
  - Animal gut: flips to 0.44×, probably because host species is confounded with temperature.
  - Unspecified gut: flips sign once GDP and sanitation are added (only 9 countries).
  - Soil, freshwater and sediment: all CIs cross 1 in the within-project model.
- **Sewage, the main test.** Many runs come from a few sites (431 runs from Denmark alone), so the run-level estimate counts repeated samples as independent. With **one point per site** (271 sites, adjusted for GDP, sanitation and depth):
  - all sites: 1.05× (0.85-1.31), p = 0.64
  - one point per country: 1.04× (0.77-1.41)
  - without Denmark: 0.99× (0.81-1.22)
- **Only exception: the 2016 global pilot alone** (one lab protocol, 189 runs, about 62 countries): 1.38× (1.12-1.69), p = 0.002. But Munk et al. note that shipping time to Denmark was confounded with distance. Warmer countries are mostly farther away, so this can't be separated from transport effects.

**Conclusion so far:** there is no robust temperature association in environmental or sewage metagenomes once repeated samples from the same site and project effects are handled. This is an honest null, and it is the same lesson as the CGM paper: naive analysis overstates effects. It weakens temperature as the headline. Options for the headline:
- **(a)** Make RQ3, environment prediction and generalisation to unseen projects/regions, the main result, with RQ2 as a carefully reported null.
- **(b)** Add antibiotic-use data and season (collection month vs local monthly temperature) before concluding.

The forest plot axis labels in fig 4 need tidying before any write-up.

### RQ3 done (2026-11-26): predicting environment on unseen data. **Now the headline**
Code: `scripts/build_gene_matrix.py`, `scripts/predict_environment.py`, `scripts/explain_environment.py`, `scripts/fig_prediction.py`. Numbers: `results/gene_matrix_summary.json`, `results/env_prediction_summary.csv`, `results/env_prediction_folds.csv`, `results/env_prediction_oof_lightgbm.csv`, `results/confusion_unseen_project.csv`, `results/env_top_genes_shap.csv`, `results/env_prediction_log.txt`. Figures: `figures/fig5_prediction_schemes.png`, `figures/fig6_confusion_unseen_project.png`.

**Setup:**
- **Data:** 15,406 runs in 8 environments, each capped at 4,000 (seed 0). The unspecified gut group is dropped because its host is unknown.
- **Features:** 422 resistance-gene families present in ≥ 1% of runs, as log10(FPKM+1).
- **Three ways of testing:**
  1. Random 5-fold.
  2. Unseen projects: 5-fold StratifiedGroupKFold by project.
  3. Unseen continent: each of 6 land continents held out in turn. Any project that appears in the held-out continent is also removed from training. Ocean-labelled runs only ever train.

**Results (balanced accuracy, mean ± SD over folds; chance = 0.125):**

| Model | Random split | Unseen projects | Unseen continent |
|---|---|---|---|
| Majority class | 0.125 | 0.125 | 0.143 |
| Logistic regression | 0.760 ± 0.024 | 0.644 ± 0.023 | 0.585 ± 0.046 |
| LightGBM | **0.779 ± 0.026** | **0.664 ± 0.043** | **0.612 ± 0.103** |

- **A random split overstates accuracy:** from 0.78 to 0.66 on unseen projects and 0.61 on an unseen continent. This is the same lesson as the CGM paper, at a different scale.
- **The resistome still identifies its environment well above chance on data it never saw.**
- **Unseen continent, by held-out continent (LightGBM):** Asia 0.73, Oceania 0.70, Europe 0.67, Africa 0.58, North America 0.54, South America 0.46. Holding out North America removes a third of the training data.
- **Adding total load and richness changes little:** 0.667 on unseen projects. So composition carries the signal, not the load level that is affected by the normalisation caveat.

**Unseen projects, recall per environment:**
- Well recognised: human 0.94, sewage 0.88, marine 0.87, animal gut 0.78, soil 0.78.
- Poorly recognised: freshwater 0.45 (26% called marine), sediment 0.34, indoor air 0.37 (47% called human). The indoor-air confusion is plausible biology, since indoor air carries human skin and gut bacteria.

**Marker genes (SHAP on a model fit to all runs; descriptive):**

| Environment | Marker genes (share of runs carrying each gene) |
|---|---|
| Sewage | blaOXA-10, blaOXA-129, mef(B), mef(C), msr(E), aadA5: 73-86% of sewage runs, ≤ 5% elsewhere |
| Animal gut | lnu(C), cfr(C) (cfr confers linezolid/oxazolidinone resistance) |
| Indoor air | tet(K), msr(A), vga(A), mph(C): mostly staphylococcal genes, consistent with human skin shedding |
| Soil | ole(C), van glycopeptide operons, which are typical of soil Actinobacteria |
| Marine | marked by the *absence* of gut tetracycline genes tet(W), tet(Q) |

**Notes:**
- Gene-family collapsing is imperfect for names with extra underscores (e.g. "tet(44)" and "tet(44)_1"). Fix this in the build script before the write-up.
- The marker genes are a description, not out-of-sample evidence.

### RQ4 done (2026-11-26): bridge genes and gene-sharing network
Code: `scripts/gene_network.py`, `scripts/fig_network.py`. Numbers: `results/bridge_genes.csv`, `results/network_summary.json`, `results/network_nodes.csv`, `results/network_edges.csv`, `results/network_communities.csv`, `results/arg_network.graphml` (opens in Cytoscape/Gephi). Figures: `figures/fig7_bridge_genes.png`, `figures/fig8_cooccurrence_network.png`.

**Gene-name fix applied first:** some ResFinder accessions contain underscores (NC_, NG_, ENA_), so a few alleles were not collapsed into their gene family. The gene matrix now has 416 families (was 422). RQ3 prediction and SHAP are being re-run on the corrected matrix.

**Method:**
- **Prevalence** = mean of per-project prevalence, over projects with at least 3 runs, so one large project can't dominate.
- **Bridge gene** = ≥ 10% prevalence in a host gut (human or animal) **and** ≥ 10% in a natural environment (soil, freshwater, marine or sediment).
- **Network:**
  - **Edge test:** the φ correlation of gene presence, measured **after centring within each environment**. Two genes therefore only link if they co-occur beyond simply sharing a habitat. This is typically because they sit on the same genome or mobile element.
  - **Stability:** an edge is kept only if φ ≥ 0.4 in ≥ 90% of 50 project-level bootstrap resamples.
  - **Scope:** 274 genes with ≥ 2% prevalence were tested.

**Results:**
- **38 of 416 genes are bridges; 35 of them are also in ≥ 10% of sewage runs.** The strongest are tet(C), sul1, oqxB, ant(3'')-Ia, sul2, aph(3'')-Ib, aph(6)-Id and tet(A). Each sits in 27-46% of natural-environment runs, 14-44% of host-gut runs and 58-85% of sewage runs. Literature check: Gillings et al. 2015 (ISME J 9:1269) propose the class 1 integron-integrase gene intI1, not sul1, as the pollution proxy; sul1 is commonly linked to intI1 but they state targeting specific resistance genes such as sul or tet is not a generic measure. So describe sul1 as integron-associated, not as a validated marker.
- **Stable network:** 106 genes, 171 edges and 25 communities. The clearest modules:
  - **Gut-anaerobe module (16 genes):** tet(Q), tet(W), tet(O), tet(32), tet(40), tet(44), cfr(C), lnu(C), ant(6)-Ia, home human/animal gut. These are typical gut tetracycline genes. cfr(C) and lnu(C) link into it.
  - **Mobile multi-drug bundle (9 genes):** sul2, aph(3'')-Ib, aph(6)-Id, tet(A), ant(3'')-Ia, aadA2, cmlA1, mef(B), plus sul1 attached. Most are bridge genes. This is consistent with genes carried together on integrons/plasmids, which is the likely route between host and environment.
  - **Sewage beta-lactam/macrolide modules:** blaOXA-10/101/205/2/119, mph(G), mph(E), aadA13. There is also a tight cluster of blaOXA-211/280/281/333/334/373 with aac(3)-Ia. These may be intrinsic genes of one bacterial group; check the genus before interpreting.
- **No soil, freshwater, marine or sediment gene formed a stable edge.** Natural-environment resistomes are sparse and diverse, so co-occurrence there is weak. The bridges are the links between them.

**Caveats:**
- **Indoor air is "home" to some genes only because it has few projects (27).** Treat those home labels as unreliable.
- **Co-occurrence is not proof of physical linkage.** Confirming it needs assembly or long reads (out of scope).

### Gene-name fix verified (2026-11-26), taxonomy control running
**Fix:** ResFinder accessions with underscores (NC_, NG_, ENA_) were not collapsed to gene families; the regex in `build_gene_matrix.py` and `explain_environment.py` now handles them (416 families, was 422). RQ3 was rerun on the corrected matrix and **barely changed**: balanced accuracy (LightGBM, genes only) is 0.779 random, 0.668 unseen projects (was 0.664), 0.605 unseen continent (was 0.612). Marker genes are the same. The network (RQ4) was built on the corrected matrix. Treat the corrected numbers as the ones to cite; the RQ3 section above shows the earlier values.

**Taxonomy control (the main open threat to the headline):** does the resistome predict environment beyond which bacteria are present? Code: `scripts/build_genus_matrix.py` (streams the 6.4 GB `rRNA.tsv`; 15,406 runs, 5,974 genera in ≥ 1% of runs, no runs missing), `scripts/taxonomy_control.py`. Compares ARG only, genus only (CLR) and ARG + genus (LightGBM, identical folds) on all 8 environments and on the 4 hardest (soil, freshwater, marine, sediment), random and unseen-project splits. Also measures resistome-vs-bacteriome distance coupling within each environment.
- **Status:** running at full design (no feature reduction). It is slow because the genus models have 5,974 features: ARG only took 122 s per configuration, genus only took 3,788 s. Expect several more hours.
- **Fairness caveat:** genus models have about 14× more features than the resistome (416). If bacteria win, part of that is feature count. A follow-up with the 416 most common genera is the fair comparison.
- **Results: pending.** Outputs will land in `results/taxonomy_control_summary.csv`, `taxonomy_control_folds.csv`, `resistome_taxonomy_coupling.json`.

### Research questions
1. **Environment type:** How much of resistome composition is explained by the source (sewage vs gut vs soil vs water vs animal)? Which drug classes mark each?
2. **Climate and sanitation (the headline):** In sewage and human-gut samples, is ARG load linked to local temperature *after* adjusting for sanitation, income and antibiotic use? Is it nonlinear?
3. **Generalisation (your CGM rigour, carried over):** Can a model predict a site's resistome profile from environmental + socioeconomic covariates and from its bacterial genera, **tested on whole world regions and countries it never saw**? Random-split accuracy is reported only to show how much it overstates.
4. **Network view (optional, a Pržulj hook):** Which ARGs co-occur across environments? Are there "bridge" ARGs shared between sewage, gut and soil (One Health transmission routes)?

### Methods
- **Normalisation:** ARG counts → per-gene-length, per-million bacterial reads (as Munk/Martiny do). Aggregate to drug class via ResFinder annotations. Use **CLR transform** for composition (resistome data is compositional: percentages, not absolute amounts).
- **Baselines first:** mean-by-region predictor; ridge/linear regression on covariates; PERMANOVA (`skbio`) for variance explained by environment, region and year.
- **Models:** gradient boosting (LightGBM) and a small MLP. Leave-one-region-out and leave-one-country-out CV. Grouped CV by study/BioProject too, because samples from one study share lab protocols (Munk names protocol differences as a limit).
- **Confounding guardrails:** sequencing depth, study/BioProject, year, and read length as nuisance covariates. A mixed model with study as random effect for the temperature question (statsmodels). Report effect sizes with bootstrap intervals clustered by study.
- **Interpretability:** SHAP on the boosting models; partial-dependence for temperature.
- **Rules from the CGM project:** every number comes from a logged run in `results/`; never invent; a number audit before anything is shared.

### Figures that will carry the application
1. World map of sewage ARG load (sampled sites only), with the under-sampled regions visible.
2. UMAP/PCA of resistome profiles coloured by environment type.
3. Drug-class heatmap: environment × class.
4. Temperature vs ARG load (adjusted), with the uncertainty band.
5. Random split vs leave-region-out performance (the "honest evaluation" figure, mirroring CGM).
6. ARG co-occurrence network, with bridge genes highlighted.

### Timeline (your pace; the application closes 22 January)
The CGM preprint is still open (7 placeholders, GitHub repo, venue). **Finish and post that first.** It is the stronger piece. This project then runs as a focused ~10-day sprint:

| Day | Work |
|---|---|
| 1 | Go/no-go metadata check; set up repo/env on D:\ |
| 2-3 | Load ARG table, normalise, join covariates; EDA figures 1-3 |
| 4-5 | Baselines, PERMANOVA; RQ1 |
| 6-7 | Temperature/sanitation mixed models; RQ2 |
| 8 | Leave-region-out models + SHAP; RQ3 |
| 9 | Network (if time); figures final |
| 10 | Short write-up (4-6 page preprint or a research-statement section + GitHub) |

### How to use it in the application
- **Research statement:** two threads, one method. *Personalised* (CGM, the person's own biology) and *environmental* (resistome, the shared biology of places). Both use strict out-of-group evaluation. This maps onto the division's "AI for health" and "Microbiome and Environmental Health Genomics".
- **For Prof. Ahmed:** send him a one-page summary + the GitHub link so his letter can speak to concrete bioinformatics/ML work you did, not only coursework.
- **UAE angle (state carefully):** AMR is a WHO priority and the Gulf region is under-represented in public metagenomes. Do not claim UAE-specific findings unless the metadata actually contains UAE samples.

## Open items to verify before relying on them
- Accompanying paper citation: RESOLVED (see Data section).
- Metadata fields and per-environment counts (Day-1 check).
- MacFadden 2018 effect numbers: RESOLVED from PMC6201249 (Supplementary Table 3 antibiotic list not read).
- Which antibiotic-use dataset to use (GLASS-AMC vs IHME/GRAM) and its licence.

## Sources
- Prof. Jawed Ahmed author bio: https://www.mecs-press.org/authors/116751.html
- MBZUAI Biological and Life Sciences Division: https://mbzuai.ac.ae/research/biological-and-life-sciences-division/
- MBZUAI division faculty: https://mbzuai.ac.ae/research/biological-and-life-sciences-division/faculty/
- MBZUAI adaptive health / epigenetics article: https://mbzuai.ac.ae/news/how-population-scale-epigenetics-could-transform-healthcare-in-the-uae/
- Munk et al. 2022, Nat Commun: https://pmc.ncbi.nlm.nih.gov/articles/PMC9715550
- 214K metagenome resistome dataset (CC BY 4.0): https://zenodo.org/records/7553776

## Taxonomy control: RESULTS (2026-11-26)
LightGBM, same runs and folds. Balanced accuracy (mean over 5 folds):
| subset | scheme | ARG only | genus only | ARG + genus |
|---|---|---|---|---|
| all 8 envs | random | 0.779 | 0.919 | 0.925 |
| all 8 envs | unseen project | 0.668 | 0.798 | 0.800 |
| hard 4 (fresh/marine/sed/soil) | random | 0.684 | 0.887 | 0.889 |
| hard 4 | unseen project | 0.633 | 0.846 | 0.850 |
Reading: bacterial makeup predicts environment better than the resistome; adding ARGs to genus adds ~0.002-0.005 (inside SD of 0.04-0.06). The resistome headline therefore weakens to "resistome carries environment signal, but largely tracks who is there". Caveat: 5,974 genus vs 416 gene features (matched-feature follow-up not run).
Bray-Curtis coupling (Spearman, resistome vs bacteriome distances within env; empty runs dropped; first version gave NaN from 0/0 rows, fixed in scripts/coupling_fix.py):
human 0.70, animal gut 0.80, sewage 0.82, indoor air 0.75 (tightly coupled); soil 0.45, marine 0.29, freshwater 0.16, sediment 0.15 (weakly coupled: resistome carries information beyond taxonomy there).
Figure: figures/fig9_taxonomy_control.png (coupling not plotted).

## Matched-feature follow-up (2026-11-26)
Top-416 genera (by run prevalence) vs 416 ARG genes, same folds (scripts/taxonomy_matched.py; results/taxonomy_matched_summary.csv).
Balanced accuracy: all 8 unseen project: ARG 0.668 | genus416 0.788 | both 0.798. Hard 4 unseen project: ARG 0.633 | genus416 0.834 | both 0.835. Random splits: 0.908 / 0.915 (all 8), 0.863 / 0.868 (hard 4).
Conclusion: the bacterial advantage is NOT a feature-count artefact (0.79-0.83 with only 416 genera). ARGs add +0.001 to +0.010, within SD (~0.05).

## Coupling robustness (2026-11-27; scripts/coupling_robust.py, results/coupling_robust.json)
Spearman of Bray-Curtis(resistome) vs Bray-Curtis(genus), mean [95% interval over 30 project-balanced resamples]:
air 0.72 [0.68,0.75]; animal gut 0.68 [0.66,0.69]; human 0.66 [0.63,0.70]; sewage 0.65 [0.62,0.67] -> HIGH
soil 0.42 [0.36,0.47]; marine 0.35 [0.32,0.39] -> MEDIUM; freshwater 0.18 [0.14,0.22]; sediment 0.17 [0.14,0.20] -> LOW
Platform: Illumina-only gives the same numbers (>=98% Illumina except human 89%) -> platform is not driving it.
Within-project (>=20 runs/project): gut 0.52, human 0.44, sewage 0.63, air 0.65 (still high); soil 0.34, marine 0.29, freshwater 0.37 (only 13 projects); sediment untestable (2 projects).
Between-project means: not comparable (averaging inflates correlation; marine/soil 0.72-0.74), but sediment 0.19 / freshwater 0.29 stay low.
Solid claim: gut/sewage/air high vs freshwater/sediment low. Marine/soil intermediate. NOT yet ruled out: low coupling partly measurement noise (low-load environments detect few ARGs -> noisy Bray-Curtis). Next test: restrict to runs with high richness / subsample depth-matched.

## Richness-matched coupling (2026-11-28; scripts/coupling_richness.py, results/coupling_richness.json)
Median ARG richness per run: sewage 112, air 52, gut 41, human 27, freshwater 8, sediment 7, soil 6, marine 5. Coupling RISES with richness in nearly every environment (noise matters).
Matched at richness 10-24: gut 0.74, human 0.59, soil 0.57, sewage 0.41 (67 runs only), sediment 0.26, marine 0.25, freshwater 0.07.
At 25-49: gut 0.80, soil 0.64 (64 runs), human 0.58, marine 0.49, freshwater 0.30 (74 runs), sewage 0.42 (85 runs).
At 50+: freshwater 0.59 (31 projects), gut 0.76, sewage 0.68, human 0.66, air 0.63.
Conclusion: most of the earlier gut/sewage-vs-soil/water contrast is a detection-depth artefact. Soil and freshwater (at high richness) look as coupled as human. Possible genuine residual decoupling: marine and sediment at 10-24 (0.25-0.26), freshwater at 10-24 (0.07). Several cells have small n and CIs from resampling a near-identical set (degenerate). The "decoupled resistome in natural environments" headline is NOT supported as a general claim.

## RQ1 PERMANOVA (2026-11-28; scripts/permanova.py, results/permanova.json)
Bray-Curtis, own implementation (Gower-centred, QR projection). Sample <=8 runs/project, <=300/env (1,963 runs, 1,167 projects; gut 103 and air 60 limited by project cap). p-values by permuting labels across projects (499 perms; floor p=0.002).
Marginal R2 (resistome | bacteriome): environment 0.162 | 0.162; continent 0.052 | 0.043; year 0.025 | 0.038; platform 0.004 | 0.004. Sequential (env, +continent, +year, +platform) total 0.206 | 0.214. Richness>=10 subset: env 0.179 | 0.182, total 0.231 | 0.233. Env and continent p=0.002 (project-level) for both.
Reading: environment is the largest measured factor (~16-18%), same for resistome and bacteriome; platform negligible; ~77-80% of variation unexplained (within-environment, study-specific). Caveat: year as many categories inflates its R2 slightly; adjusted R2 not computed. PERMANOVA also sensitive to dispersion differences (betadisper not run).

## Literature verification (2026-12-08; sources PMC/Zenodo, Nature pages not opened)
- Dataset paper: Martiny et al. PLoS Biol 2022;20(9):e3001792 (PMC9447899). CC BY 4.0. 214,095 runs / 146,732 samples / 6,307 projects. Title says "antimicrobial resistome".
- MacFadden 2018: 41 US states, 4.2% per 10 °C (E. coli adjusted). My earlier "US cities" was wrong.
- Munk 2022 (Nat Commun 13:7251, doi 10.1038/s41467-022-34312-7): 757 samples, 243 cities, 101 countries; region explains 16.2% (PERMANOVA); association 0.871 (n=757). "Procrustes" label not confirmed.
- sul1: source recommends intI1, not sul1. Open: no second source that uses sul1 as a marker was found.
- Not read in full: Gillings and Munk texts were read up to ~100k characters; quotes should be re-checked before citing.

## PERMANOVA follow-up (2026-12-08; scripts/permanova_adjusted.py, results/permanova_adjusted.json)
Adjusted R2 (resistome | bacteriome): env 0.159 | 0.159; continent 0.046 | 0.037; year as categories 0.016 | 0.029; year as one linear term 0.004 | 0.006; platform 0.002 | 0.002. All factors: 0.190 | 0.197 (year categorical) or 0.182 | 0.179 (year linear). So the earlier year effect was mostly inflated by many categories; true year effect is tiny.
Dispersion test: environments differ in spread (resistome F=79.8, bacteriome F=37.5, perm p=0.002 for both; mean distance to centroid resistome 0.60 human to 0.75 marine). So part of the environment R2 may come from spread differences rather than only centre shifts; read the env result as "environments differ in centre and/or spread". Run-level only; not project-level permuted.
Figures: fig4 relabelled in plain language; fig10 added (coupling by richness band).

## Shipping-distance confound check: 2016 global sewage pilot PRJEB13831 (2026-12-27; scripts/sewage_pilot_distance.py, results/sewage_pilot_distance.json)
Question: In the one exception where sewage load rose with temperature (PRJEB13831: 1.38x per +10 °C, p=0.0023), is great-circle shipping distance to Copenhagen/DTU (55.6761°N, 12.5683°E) confounding the temperature effect?
Data: 189 runs from 59 countries; distance range 0–18,133 km (median 4,846 km); correlation with temperature r=0.462 (linear) / 0.491 (log10 distance). VIF in joint model: t10=2.22, dist_1000km=1.35.
- Run-level (n=189, clustered by country): temp-only 1.378x (p=0.0023); distance-only linear 1.020x/1000 km (p=0.165), log 1.172x (p=0.065). Joint temp + linear distance: **temp stays 1.380x (p=0.0084)**, **distance drops to 1.000x (p=0.978)**. Joint temp + log distance: **temp 1.342x (p=0.0094)**, **log distance 1.055x (p=0.411)**.
- Country-level collapse (n=59 countries, HC3): temp-only drops to **1.200x (CI -0.042 to 0.201, p=0.202)**; joint temp + linear distance **1.209x (p=0.371)**, distance **0.998x (p=0.955)**; joint temp + log distance **1.184x (p=0.335)**, log distance **1.032x (p=0.880)**.
Conclusion: Shipping distance proxy does **not** explain the PRJEB13831 run-level temperature slope—repeated samples within countries do. Collapsed to one point per country (n=59), even the single-protocol 2016 pilot is non-significant. Caveat: great-circle distance is only a proxy for actual cold-chain transit duration.

## Zero-ARG-hit runs analysis (2026-12-27; scripts/zero_arg_analysis.py, results/zero_arg_summary.json, results/zero_arg_by_env.csv)
Counts: 214,022 metadata runs -> 119,232 with >=1 ARG hit, **93,123 zero-hit runs in diversity.tsv (43.85%)**, 1,667 absent from both (212,355 analyzed). Project-level: 426 of 6,304 projects are 100% zero-hit; 5,365 are 0% zero-hit.
Zero-hit rate & median raw reads (hit vs zero):
- marine: 81.26% (20.6M vs 97.6k); freshwater: 69.01% (22.8M vs 65.5k); sediment: 57.33% (20.5M vs 59.6k); soil: 51.21% (27.0M vs 37.2k); human: 39.27% (5.57M vs 25.9k); gut_unspecified: 11.94% (4.00M vs 184k); air_indoor: 4.29% (1.80M vs 1.76M); oral: 1.79% (246k vs 162k); sewage: 1.55% (11.4M vs 3.14M); animal_gut: 0.55% (3.11M vs 1.57M).
Platform: LS454 91.38% zero-hit (median 7.8k reads), ILLUMINA 43.83% (1.15M), ION_TORRENT 8.19% (3.52M), OXFORD_NANOPORE 3.63% (187k).
Logistic model predicting zero-hit (n=163,868 runs, 3,997 projects clustered, reference=human):
- Depth + platform alone: pseudo-R2 = **0.7638**; adding environment: pseudo-R2 = **0.8524** (+0.0886).
- Adjusted odds ratios for zero ARG hit vs human: sediment **99.6**, soil **59.2**, marine **48.5**, freshwater **31.1** (all p<1e-7); sewage **1.03** (p=0.963); animal_gut **0.144** (p=0.013); oral **0.062** (p=1.7e-11).
Conclusion: Missing ARG hits are overwhelmingly a **sequencing-depth phenomenon** (200-700x fewer raw reads in zero-hit natural/human runs), with a strong residual environment signal even after adjusting for depth and platform.

## Recovered human body sites from ENA metadata (2026-12-27; scripts/recover_human_bodysite.py, results/human_bodysite_summary.json, results/human_bodysite_recovered.csv)
Queried ENA Portal API at study level for all **314 QC-filtered generic `"Homo sapiens"` projects** (32,975 runs; 314/314 fetched in 57.4s, 0 failures, **32,964 matched**).
- **Resolved: 24,822 / 32,975 (75.28%)** across 6 body sites (plus 8,153 unresolved, 24.72%, median load 123,164, richness 42):
  - `human_gut`: **22,512 (68.27%)**, 187 projects — median load 134,334, richness 44.
  - `human_skin`: **1,150 (3.49%)**, 13 projects — median load 22,226, richness 40.
  - `human_oral`: **910 (2.76%)**, 25 projects — median load 64,022, richness 40.
  - `human_airway`: **162 (0.49%)**, 11 projects — median load 71,324, richness 22.
  - `human_urine_blood`: **62 (0.19%)**, 7 projects — median load 116.5, richness 3.5.
  - `human_vaginal`: **26 (0.08%)**, 5 projects — median load 1,939, richness 14.
Conclusion: The generic `"Homo sapiens"` pool is overwhelmingly **gut** (90.7% of resolved runs), while the ~7% non-gut runs (especially skin, oral, vaginal, and urine/blood) carry 2–1,000× lower median ARG loads—explaining part of the human-group spread and informing why indoor-air skin bacteria confusable with `"human"` appeared earlier. All four optional follow-up analyses are now complete.

## Sampling-month temperature & antibiotic-use adjustment (2026-12-27; scripts/climate_monthly_amu.py, results/climate_monthly_amu.json)
Data added to D:\MBZUAI_data\resistome\: WorldClim v2.1 monthly `tavg` 10m rasters (wc2.1_10m_tavg_01..12.tif; sanity: Copenhagen Jan 0.8/Jul 16.9 °C, Delhi 14.4/30.9 °C, Abu Dhabi 18.8/34.6 °C) and WHO GLASS antibiotic consumption via OWID (2016–2023 mean, DDDs/1,000 inhabitants/day; 73 countries total, 51 matched in data).
Coverage: 28,803 filtered runs with sampling-month temp (`YYYY-MM`); 14,744 runs matched to WHO GLASS AMU.
- **Sewage, monthly vs annual temp (same subset, n=1,193 runs, 268 sites):** Run-level (clustered by project) drops from 1.451x (p=0.0043) to 1.152x (p=0.031); **site-level adjusted (n=268)** is null for both (annual 1.049x, p=0.681; **monthly 0.912x, p=0.367**). Country-level (n=65): monthly **0.924x (p=0.456)**. No-Denmark (n=246 sites): monthly **0.860x (p=0.060)**. PRJEB13831 country-level (n=59): monthly **1.087x (p=0.389)**.
- **Other environments, monthly temp:** human (n=13,939; site-level n=600), soil (n=1,687; site-level n=197, 0.827x, p=0.136), freshwater (n=992; site-level n=193, 1.154x, p=0.674), and animal_gut (n=1,811; site-level n=28, 0.488x, p=0.284) are all null.
- **Exploratory flag — sediment (n=419 runs, 99 sites):** positive association with sampling-month temp (site-level adjusted **1.762x, p=0.0032**; within-project FE **1.604x, p=0.025**). Treat as exploratory pending independent replication (multiple comparisons, modest n=99 sites).
- **Antibiotic consumption (WHO GLASS AMU, sewage: n=803 runs, 142 sites, 35 countries):** Adding AMU barely moves the temp estimate (site-level 1.229x, p=0.078 -> **1.205x, p=0.113**; country-level 1.185x, p=0.237 -> **1.148x, p=0.329**). AMU itself (per +10 DDD/1,000/day) is borderline/null (site-level **1.218x, p=0.085**; country-level **1.194x, p=0.152**). Human (22 countries) and soil (9 countries) are both null. Caveat: WHO GLASS reports 2016–2023 human national usage only (not veterinary/agricultural use, and missing major countries such as the USA, China, and India).
