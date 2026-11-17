# Multi-Nucleotide Mutations on the SARS-CoV-2 Phylogeny

Full write-up: [REPORT.md](REPORT.md)

Jade Cruz · Undergraduate research in the Russ Corbett-Detig Lab, UC Santa Cruz

## Question
Most mutation models assume point mutations happen independently. Multi-nucleotide mutations (MNMs) are two or more nearby substitutions created in a *single* event, for example by an error-prone polymerase. If MNMs are common, mutations that arose on the same branch of the phylogeny should sit closer together than chance would predict.

## Method
1. Data. A mutation-annotated tree, in which every branch is labeled with the substitutions that occurred on it. The full public tree comes from [UShER](https://usher-wiki.readthedocs.io/) (Ultrafast Sample placement on Existing tRees) and is read with Big Tree Explorer (BTE). For a smaller real tree, mutations can be placed on the branches with parsimony (`scripts/place_mutations_parsimony.py`).
2. Statistic. For each mutation on a branch with ≥ 2 mutations, compute the distance (bp) to the nearest other mutation on the same branch.
3. Null model (permutation). Shuffle which branch each mutation belongs to, keeping every branch's mutation count fixed. This keeps branch lengths intact and only breaks the link between a mutation and its branch-mates.
   - Stricter null: shuffle only within substitution type (C>T, G>T, …), so clustering caused by the mutation spectrum (e.g. APOBEC-driven C>T) isn't mistaken for MNMs.
4. Effect size, not just a p-value. For thresholds d = 1, 2, 5, 10, 20, 50 bp: the observed vs. expected number of mutations whose nearest neighbor is ≤ d bp away, the obs/exp ratio, and a permutation p-value. A Kolmogorov–Smirnov (KS) test is also reported for comparison with the original project.

## Original findings
- Observed nearest-neighbor distances differed from the permutation null (KS test, p < 0.05).
- The difference was concentrated at short distances: more same-branch pairs a few bases apart than expected. This is consistent with MNMs and/or mutational hotspots.
- Write-up: *Evolution of Multi-Nucleotide Mutations (MNMs) Across Phylogenies* (literature review + analysis).

## Pipeline check on simulated data
Before running on a real tree, the pipeline was tested on a simulated tree (12,140 branches) with 3% of branches carrying one planted MNM (a pair 1–10 bp apart), plus a control with no MNMs.

| Threshold | Planted MNMs: obs / exp | No MNMs: obs / exp |
|---|---|---|
| ≤ 1 bp | 114 / 8.4 (13.6×) | 8 / 8.3 (0.97×) |
| ≤ 5 bp | 574 / 31.2 (18.4×) | 24 / 30.4 (0.79×) |
| ≤ 10 bp | 1,176 / 59.4 (19.8×) | 42 / 56.8 (0.74×) |
| ≤ 50 bp | 1,369 / 285.3 (4.8×) | 248 / 273.6 (0.91×) |

The pipeline recovers the planted signal (permutation p = 0.005, the smallest possible with 200 permutations). It is calibrated when there is no signal (all p > 0.38, ratios around 1).

![Simulated obs/exp](figures/simulated_obs_exp_ratio.png)

## Results on a real SARS-CoV-2 tree
The real test uses the global tree that ships with UShER's test data: 422 early-pandemic genomes (2019–2020) and 423 variable sites. Mutations were placed on branches with Fitch–Hartigan parsimony, which gave 500 mutations on 283 branches (132 branches with ≥ 2 mutations). Each analysis used 1,000 permutations.

| Threshold | All branches: obs / exp | Genome ends masked | Internal branches only |
|---|---|---|---|
| ≤ 1 bp | 12 / 1.8 (6.8×, p = 0.001) | 9 / 1.8 (5.0×, p = 0.002) | 3 / 0.6 (5.0×, p = 0.03) |
| ≤ 5 bp | 20 / 2.1 (9.6×, p = 0.001) | 13 / 2.0 (6.4×, p = 0.001) | 3 / 0.7 (4.4×, p = 0.05) |
| ≤ 10 bp | 24 / 2.6 (9.1×, p = 0.001) | 17 / 2.6 (6.5×, p = 0.001) | 3 / 0.8 (3.6×, p = 0.07) |
| ≤ 50 bp | 26 / 4.9 (5.4×, p = 0.001) | 19 / 4.7 (4.0×, p = 0.001) | 3 / 1.3 (2.4×, p = 0.13) |

- Same-branch mutations sit 5–10 times closer together than chance predicts, and the excess holds under the stricter substitution-type null (4.6–7.3×).
- The KS test was not significant (p = 0.29). With only 500 mutations it misses an effect that the obs/exp counts pick up clearly.
- The clearest case is a known MNM: G28881A, G28882A and G28883C on one internal branch shared by 74 of the 422 genomes. This three-base change (GGG → AAC) creates the R203K/G204R change in the nucleocapsid protein.
- Most of the other close pairs are on tip branches (single genomes), several near the 3′ end of the genome. Those can be real MNMs, but they can also be sequencing errors, so the masked and internal-only versions are the more cautious results.

![Real tree obs/exp](figures/real_tree_obs_exp_ratio.png)

## Run it
```bash
pip install -r requirements.txt

# Real tree from UShER's test data (small, no extra tools needed)
curl -o data/raw/global_phylo.nh https://raw.githubusercontent.com/yatisht/usher/master/test/global_phylo.nh
curl -o data/raw/global_samples.vcf https://raw.githubusercontent.com/yatisht/usher/master/test/global_samples.vcf
python scripts/place_mutations_parsimony.py --tree data/raw/global_phylo.nh \
    --vcf data/raw/global_samples.vcf --output data/processed/real_tree_branch_mutations.tsv.gz
python scripts/run_analysis.py --input data/processed/real_tree_branch_mutations.tsv.gz \
    --label real_tree --permutations 1000
#   add --mask-ends and/or --internal-only to the first command for the sensitivity versions

# Full public tree (~1 GB, needs BTE: conda install -c bioconda -c conda-forge bte)
#   download public-latest.all.masked.pb.gz from the UCSC UShER downloads
#   (hgdownload.gi.ucsc.edu -> goldenPath/wuhCor1/UShER_SARS-CoV-2/) into data/raw/
python scripts/extract_branch_mutations.py --tree data/raw/public-latest.all.masked.pb.gz \
    --output data/processed/branch_mutations.tsv.gz
python scripts/run_analysis.py --input data/processed/branch_mutations.tsv.gz --label full_tree

# Simulation check and tests
python scripts/simulate_tree.py --output data/processed/simulated_branch_mutations.tsv.gz
python scripts/run_analysis.py --input data/processed/simulated_branch_mutations.tsv.gz --label simulated
python -m pytest
```

## Limitations and next steps
- Hotspots vs. MNMs. Recurrent mutation at hotspot sites can create clustering without a single multi-base event. Next: compare against a null that preserves each site's mutation frequency.
- Sequencing and consensus artifacts (e.g. near amplicon boundaries) can look like adjacent substitutions. The masked and internal-only runs reduce this; the full masked public tree would reduce it further.
- Small real tree. 422 genomes is enough to see the effect but not to compare lineages. Next: run the same code on the full public tree.
- Rates over time and lineage (the original big question): model the MNM fraction by Pango lineage and collection date, e.g. a Poisson or negative-binomial regression of close-pair counts with total mutations as an offset.
- SARS-CoV-2 has a linear ~29.9 kb genome, so distances here do not wrap around (the original code treated it as circular).

## Layout
```
src/mnm/analysis.py                    distances, permutation nulls, effect sizes, KS
scripts/place_mutations_parsimony.py   Newick tree + VCF -> per-branch mutation table (parsimony)
scripts/extract_branch_mutations.py    full UShER tree -> per-branch mutation table (needs BTE)
scripts/simulate_tree.py               synthetic data with planted MNMs
scripts/run_analysis.py                runs everything, writes results/ and figures/
tests/                                 unit tests (pytest)
```
