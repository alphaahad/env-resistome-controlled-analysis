# Project summary: Does the resistome tell us more about an environment than the bacteria do?

**Ahad Nadeem** | Computational biology, antimicrobial resistance (AMR) in environmental metagenomes
Code and results: github.com/alphaahad/env-resistome-mbzuai (private; I can add you)

## Question
Antibiotic-resistance genes (ARGs) are found in human guts, sewage, soil and water. Using a public global collection of metagenomes annotated against ResFinder, I asked: how much does the environment shape the resistome, and does the resistome carry information beyond which bacteria are present? This is a One Health question that links human, animal and environmental settings.

## Data and approach
About 15,400 quality-filtered runs from 8 environments (human gut, animal gut, sewage, soil, freshwater, marine, sediment, indoor air), 2,663 independent studies. I built the dataset, climate and country covariates, then ran statistical and machine-learning analyses. Models were always tested on studies or continents they had not seen, because random splits overstate accuracy when many runs come from one study.

## Findings
1. **Temperature:** no detectable link between local climate and resistance load once heavily over-sampled sewage studies are handled properly.
2. **Predicting environment from resistance genes:** balanced accuracy 0.78 on random splits, 0.67 on unseen studies and 0.60 on unseen continents (chance is about 0.13).
3. **Bacteria predict environment better than resistance genes** (0.80 vs 0.67 on unseen studies). Adding resistance genes to the bacteria gains almost nothing (0.00 to 0.01). This holds with equal feature counts (416 genes vs 416 genera).
4. **PERMANOVA:** environment explains about 16-18% of variation in both the resistome and the bacteriome. Sequencing platform explains under 1%. About 80% of the variation is study- and site-specific.
5. **A result that did not hold up:** an apparent contrast, where the resistome tracked the bacteria closely in gut and sewage but loosely in soil and water, was mostly an artefact of how many genes are detected per sample. Matching for richness removed most of it.
6. **Also produced:** a set of "bridge" genes shared between host guts and natural environments, and a gene co-occurrence network.

## Limits
Bacterial counts come from rRNA hits, so cross-environment load comparisons are approximate. The 93,123 zero-ARG-hit runs (43.9% of 212,355 processed runs) are overwhelmingly driven by low sequencing depth (pseudo-R2 0.764 from depth alone, rising to 0.852 with environment), though natural habitats still show far higher adjusted odds of zero hits than human samples. Checking great-circle distance to Copenhagen in the 2016 sewage pilot (PRJEB13831) ruled out distance as the driver of the run-level slope (temp 1.38x, p=0.008; distance 1.00x, p=0.98), while collapsing to one point per country (n=59) rendered the pilot non-significant (1.20x, p=0.20). Adding sampling-month temperature (WorldClim monthly `tavg`, 28,803 runs) kept sewage (site-level 0.91x, p=0.37), human, soil, freshwater, and animal gut null, with one exploratory positive signal in sediment (1.76x, p=0.003; n=99 sites). Adjusting sewage for WHO GLASS human antibiotic consumption (35 matched countries, 142 sites) did not materially change the null temperature result (1.23x to 1.21x, p=0.11; AMU 1.22x per +10 DDD/1,000/day, p=0.085). Recovering body-site metadata from ENA for all 314 generic `"Homo sapiens"` projects (32,975 QC runs; 75.3% resolved) confirmed the pool is predominantly gut (22,512 runs, median load 134k), alongside smaller skin (1,150, 22k), oral (910, 64k), airway (162, 71k), urine/blood (62, 117), and vaginal (26, 1.9k) subsets. Co-occurrence does not imply physical linkage. The data contain almost no samples from the Arabian Peninsula (7 raw UAE runs), so I make no regional claims for the Gulf.

## Next steps
All planned and follow-up analyses are complete. The remaining question is testing the exploratory sediment monthly-temperature signal on an independent cohort and preparing a manuscript if appropriate.

I would value your view on framing and on which venue suits this work.
