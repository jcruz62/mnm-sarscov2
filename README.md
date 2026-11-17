# Multi-Nucleotide Mutations on the SARS-CoV-2 Phylogeny

**Full write-up:** [REPORT.md](REPORT.md) (JAMA-style: key points, structured abstract, methods, results, discussion)

**Jade Cruz** · Rebuild of my undergraduate research in the Russ Corbett-Detig Lab, UC Santa Cruz (Aug 2024 – Mar 2025)

The original code from 2024–25 is lost. This repository rebuilds the analysis from scratch, adds effect sizes and a stricter null model, and makes it reproducible on the public tree.

## Question
Most mutation models assume point mutations happen independently. **Multi-nucleotide mutations (MNMs)** are two or more nearby substitutions created in a *single* event, for example by an error-prone polymerase. If MNMs are common, mutations that arose on the same branch of the phylogeny should sit **closer together than chance** would predict.

## Method
1. **Data.** The public SARS-CoV-2 mutation-annotated tree from [UShER](https://usher-wiki.readthedocs.io/), in which every branch is labeled with the substitutions that occurred on it. I read it with **Big Tree Explorer (BTE)**.
2. **Statistic.** For each mutation on a branch with ≥ 2 mutations, compute the distance (bp) to the nearest other mutation on the same branch.
3. **Null model (permutation).** Shuffle which branch each mutation belongs to, **keeping every branch's mutation count fixed**. This keeps branch lengths intact and only breaks the link between a mutation and its branch-mates. Repeat 200+ times.
   - **Stricter null:** shuffle only within substitution type (C>T, G>T, …), so clustering caused by the mutation spectrum (e.g. APOBEC-driven C>T) isn't mistaken for MNMs.
4. **Effect size, not just a p-value.** For thresholds d = 1, 2, 5, 10, 20, 50 bp: the observed vs. expected number of mutations whose nearest neighbor is ≤ d bp away, the obs/exp ratio, and a permutation p-value. A KS test is also reported for comparison with the original project.

## Original findings (2024–25)
- Observed nearest-neighbor distances differed from the permutation null (Kolmogorov–Smirnov, p < 0.05).
- The difference was concentrated at short distances: more same-branch pairs a few bases apart than expected. This is consistent with MNMs and/or mutational hotspots.
- Write-up: *Evolution of Multi-Nucleotide Mutations (MNMs) Across Phylogenies* (literature review + analysis).

## Pipeline check on simulated data
Before running on the real tree, the pipeline was tested on a simulated tree (12,140 branches) with **3% of branches carrying one planted MNM** (a pair 1–10 bp apart), plus a control with **no MNMs**.

| Threshold | Planted MNMs: obs / exp | No MNMs: obs / exp |
|---|---|---|
| ≤ 1 bp | 114 / 8.4 (13.6×) | 8 / 8.3 (0.97×) |
| ≤ 5 bp | 574 / 31.2 (18.4×) | 24 / 30.4 (0.79×) |
| ≤ 10 bp | 1,176 / 59.4 (19.8×) | 42 / 56.8 (0.74×) |
| ≤ 50 bp | 1,369 / 285.3 (4.8×) | 248 / 273.6 (0.91×) |

The pipeline recovers the planted signal (permutation p = 0.005, the smallest possible with 200 permutations). It is **calibrated** when there is no signal (all p > 0.38, ratios around 1).

![Simulated ECDF](figures/simulated_distance_distributions.png)
![Simulated obs/exp](figures/simulated_obs_exp_ratio.png)

## Run it on the real tree
```bash
pip install -r requirements.txt
conda install -c bioconda -c conda-forge bte        # only needed for step 1

# 1. Download a tree (~1 GB): public-latest.all.masked.pb.gz from the UCSC UShER downloads
#    (hgdownload.gi.ucsc.edu -> goldenPath/wuhCor1/UShER_SARS-CoV-2/) into data/raw/
python scripts/extract_branch_mutations.py \
    --tree data/raw/public-latest.all.masked.pb.gz \
    --output data/processed/branch_mutations.tsv.gz

# 2. Test for clustering and make figures
python scripts/run_analysis.py --input data/processed/branch_mutations.tsv.gz --label real

# Reproduce the simulation check
python scripts/simulate_tree.py --output data/processed/simulated_branch_mutations.tsv.gz
python scripts/run_analysis.py --input data/processed/simulated_branch_mutations.tsv.gz --label simulated
python -m pytest
```

## Limitations and next steps
- **Hotspots vs. MNMs.** Recurrent mutation at hotspot sites can create clustering without a single multi-base event. Next: compare against a null that preserves each *site's* mutation frequency.
- **Sequencing and consensus artifacts** (e.g. near amplicon boundaries) can look like adjacent substitutions. Next: use the masked tree and drop known problematic sites.
- **Rates over time and lineage** (the original big question): model the MNM fraction by Pango lineage and collection date, e.g. a Poisson or negative-binomial regression of close-pair counts with total mutations as an offset.
- SARS-CoV-2 has a linear ~29.9 kb genome, so distances here do not wrap around (the original code treated it as circular).

## Layout
```
src/mnm/analysis.py                  distances, permutation nulls, effect sizes, KS
scripts/extract_branch_mutations.py  UShER tree -> per-branch mutation table (needs BTE)
scripts/simulate_tree.py             synthetic data with planted MNMs
scripts/run_analysis.py              runs everything, writes results/ and figures/
tests/                               unit tests (pytest)
```
