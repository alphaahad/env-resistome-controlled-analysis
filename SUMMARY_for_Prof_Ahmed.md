# Project summary: Does the resistome tell us more about an environment than the bacteria do?

**Ahad Nadeem** | Computational biology, antimicrobial resistance (AMR) in environmental metagenomes
Code and results: github.com/alphaahad/env-resistome-mbzuai (private; I can add you)

## Question
Antibiotic-resistance genes (ARGs) are found in human guts, sewage, soil and water. Using a public global collection of metagenomes annotated against ResFinder, I asked: how much does the environment shape the resistome, and does the resistome carry information beyond which bacteria are present? This is a One Health question that links human, animal and environmental settings.

## Data and approach
About 15,400 quality-filtered runs from 8 environments (human gut, animal gut, sewage, soil, freshwater, marine, sediment, indoor air), roughly 1,200 independent studies. I built the dataset, climate and country covariates, then ran statistical and machine-learning analyses. Models were always tested on studies or continents they had not seen, because random splits overstate accuracy when many runs come from one study.

## Findings
1. **Temperature:** no detectable link between local climate and resistance load once heavily over-sampled sewage studies are handled properly.
2. **Predicting environment from resistance genes:** balanced accuracy 0.78 on random splits, 0.67 on unseen studies and 0.60 on unseen continents (chance is about 0.13).
3. **Bacteria predict environment better than resistance genes** (0.80 vs 0.67 on unseen studies). Adding resistance genes to the bacteria gains almost nothing (0.00 to 0.01). This holds with equal feature counts (416 genes vs 416 genera).
4. **PERMANOVA:** environment explains about 16-18% of variation in both the resistome and the bacteriome. Sequencing platform explains under 1%. About 80% of the variation is study- and site-specific.
5. **A result that did not hold up:** an apparent contrast, where the resistome tracked the bacteria closely in gut and sewage but loosely in soil and water, was mostly an artefact of how many genes are detected per sample. Matching for richness removed most of it.
6. **Also produced:** a set of "bridge" genes shared between host guts and natural environments, and a gene co-occurrence network.

## Limits
Bacterial counts come from rRNA hits, so cross-environment load comparisons are approximate. Runs with no ARG hits cannot be quality-filtered. Co-occurrence does not imply physical linkage. The data contain almost no samples from the Arabian Peninsula, so I make no regional claims for the Gulf.

## Next steps
Check the main literature claims, adjust year effects in PERMANOVA, test differences in sample spread between environments, and extend to antibiotic-use data.

I would value your view on framing and on which venue suits this work.
