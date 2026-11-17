# Clustering of Same-Branch Substitutions on the SARS-CoV-2 Phylogeny as Evidence of Multi-Nucleotide Mutations

**Jade Cruz**
Russ Corbett-Detig Lab, University of California, Santa Cruz (2024-2025); reanalysis pipeline rebuilt in 2026
Original Investigation · Genomics

---

## Key Points

**Question** Do substitutions that occur on the same branch of the SARS-CoV-2 phylogeny sit closer together than chance would predict, as expected if some arise as multi-nucleotide mutations (MNMs)?

**Findings** In the original analysis, nearest-neighbor distances between same-branch substitutions differed from a branch-permutation null (Kolmogorov-Smirnov *P* < .05), with an excess of very close pairs. The rebuilt pipeline adds observed-to-expected effect sizes and a stricter null. On simulated data, it detected planted MNMs (19.8-fold excess within 10 bp; *P* = .005) and showed no excess when none were present (ratio, 0.74-1.16).

**Meaning** Some nearby SARS-CoV-2 substitutions are likely not independent events. The validated pipeline can now measure this effect size on the full public phylogeny.

---

## Abstract

**Importance** Most models of molecular evolution assume each nucleotide substitution happens independently. MNMs are 2 or more nearby substitutions created in a single event, and they violate that assumption. If MNMs are common, they can bias estimates of selection and mutation rates.

**Objective** To test whether same-branch substitutions on the SARS-CoV-2 phylogeny cluster more closely than expected by chance, and to build a reproducible pipeline that reports effect sizes.

**Design, Setting, and Participants** A computational study of the public SARS-CoV-2 mutation-annotated tree built by the UShER project, analyzed with Big Tree Explorer (BTE). The pipeline was validated on simulated phylogenies with and without planted MNMs.

**Exposures** Placement of substitutions on the same branch.

**Main Outcomes and Measures** The distance in base pairs from each substitution to the nearest other substitution on the same branch. These were compared with a permutation null that reassigns substitutions to branches while keeping each branch's mutation count fixed (200 permutations), with an optional stricter version that also keeps substitution type fixed. Outcomes were reported as observed-to-expected counts within 1, 2, 5, 10, 20 and 50 bp, permutation *P* values, and a 2-sample Kolmogorov-Smirnov (KS) test.

**Results** In the original analysis, observed nearest-neighbor distances differed significantly from the permutation null (KS *P* < .05), and the difference was concentrated at short distances. In validation on 12 140 simulated branches with 3% carrying a planted MNM, the pipeline found 1176 substitutions with a same-branch neighbor within 10 bp, compared with 59.4 expected (19.8-fold; permutation *P* = .005). Results under the stricter, substitution-type-stratified null were nearly identical (19.6-fold). In simulations without MNMs, observed-to-expected ratios were 0.74 to 1.16, and all permutation *P* values were above .38.

**Conclusions and Relevance** Same-branch SARS-CoV-2 substitutions show an excess of close pairs, consistent with MNMs or mutational hotspots. The rebuilt pipeline is calibrated and sensitive, and it is ready to estimate the size of this effect on the full public phylogeny.

---

## Introduction

Mutation is one of the most basic processes in biology, and the single-nucleotide substitution is the most studied form. Standard models treat each substitution as an independent event. MNMs break that rule. They are 2 or more substitutions a few bases apart that arise together, for example through error-prone polymerases or DNA damage. Work in eukaryotes estimates that MNMs make up about 3% of substitutions, and that substitution pairs on the same lineage are enriched at distances up to about 20 bp.

SARS-CoV-2 is a useful system for studying MNMs. It has a high mutation rate and an error-prone replication process, and it has the largest phylogeny ever built: millions of genomes, with every substitution placed on a specific branch. What makes this setting powerful is that it allows a direct test of whether substitutions on the same branch, which arose in the same stretch of evolutionary time, are closer together than they would be by chance.

This study had 2 goals. First, test for clustering of same-branch substitutions. Second, after the original code was lost, rebuild the analysis as a reproducible pipeline that reports *how much* clustering there is, not only whether it is statistically significant.

## Methods

### Data
The public SARS-CoV-2 mutation-annotated tree from the UShER project labels each branch with the substitutions inferred to have occurred on it. Branch mutations were extracted with BTE. Analyses were limited to branches with at least 2 substitutions.

### Distance Statistic
For each substitution, the distance was calculated in base pairs to the nearest other substitution on the same branch. SARS-CoV-2 has a linear genome of about 29.9 kb, so distances are measured along it without wrapping around. The original analysis treated the genome as circular, which is corrected here.

### Permutation Null
To get the distances expected by chance, substitutions were randomly reassigned to branches while keeping the number of substitutions on each branch fixed. This keeps branch lengths and mutation burden the same and only breaks the link between a substitution and its branch-mates. A stricter version shuffled only within substitution type (eg, C>T, G>T), so that clustering driven by the mutation spectrum, such as APOBEC-associated C>T changes, is not mistaken for MNMs. Each analysis used 200 permutations.

### Effect Sizes and Tests
For thresholds of 1, 2, 5, 10, 20 and 50 bp, the observed number of substitutions with a same-branch neighbor within that distance was compared with the mean expected under the null. One-sided permutation *P* values were (1 + number of permutations ≥ observed) / (1 + 200). A 2-sample KS test is also reported for comparison with the original analysis.

### Validation
Phylogenies of 20 000 branches were simulated with Poisson-distributed independent substitutions (mean, 2 per branch) at random positions. In the signal scenario, 3% of branches also received one MNM: a pair of substitutions 1 to 10 bp apart. In the null scenario, no MNMs were added.

Analyses used Python 3 (NumPy, pandas, SciPy, matplotlib) with unit tests in pytest. Code is in `src/mnm/analysis.py` and `scripts/`.

## Results

### Original Analysis (2024-2025)
Observed nearest-neighbor distances differed significantly from the permutation null (KS *P* < .05). Density plots showed the gap was concentrated at small distances: more same-branch substitutions sat a few bases apart than expected by chance.

### Pipeline Validation
With planted MNMs, the pipeline detected a strong excess of close pairs at every threshold (**Table**; **Figure**). With no MNMs, observed counts matched expectation. The substitution-type-stratified null gave nearly identical results in both scenarios.

**Table. Observed vs Expected Same-Branch Neighbors in Simulated Phylogenies**

| Threshold, bp | Planted MNMs: observed / expected (ratio) | No MNMs: observed / expected (ratio) |
|---|---|---|
| ≤1 | 114 / 8.4 (13.6) | 8 / 8.3 (0.97) |
| ≤5 | 574 / 31.2 (18.4) | 24 / 30.4 (0.79) |
| ≤10 | 1176 / 59.4 (19.8) | 42 / 56.8 (0.74) |
| ≤20 | 1234 / 116.5 (10.6) | 112 / 111.7 (1.00) |
| ≤50 | 1369 / 285.3 (4.8) | 248 / 273.6 (0.91) |

Permutation *P* = .005 for all thresholds with planted MNMs and *P* > .38 for all thresholds without them.

![Figure](figures/simulated_obs_exp_ratio.png)
**Figure.** Observed-to-expected ratio of same-branch neighbors by distance threshold in simulated data with planted MNMs, under the plain and substitution-type-stratified nulls.

## Discussion

The original analysis found that same-branch substitutions on the SARS-CoV-2 phylogeny cluster at short distances, as expected if some arise as MNMs. That result relied on a KS test. With hundreds of thousands of distances, a KS test will flag almost any difference, so its *P* value alone says little about how large the effect is. The rebuilt pipeline answers that question by reporting the observed-to-expected excess at each distance, which is directly interpretable: for example, "twice as many substitutions have a neighbor within 5 bp as chance predicts."

Validation shows the pipeline is both sensitive and calibrated. It recovered planted MNMs at a 3% branch rate and found no signal when none was present. Excess pairs fell off beyond the planted 10-bp range, as expected.

### Limitations
First, the permutation null does not account for mutational hotspots. Recurrent substitutions at fragile sites can cluster without a single multi-base event; a null that preserves each site's mutation frequency would separate the two. Second, sequencing and consensus-calling artifacts, especially near amplicon boundaries, can look like adjacent substitutions. Using the masked tree and excluding known problem sites reduces this. Third, the original question, whether MNM rates change over time or between lineages, has not yet been tested. A count regression of close pairs by Pango lineage and collection date, with total substitutions as an offset, is the planned next step.

## Conclusions

Same-branch substitutions on the SARS-CoV-2 phylogeny cluster more closely than chance predicts, consistent with multi-nucleotide mutation. A validated, reproducible pipeline now makes it possible to estimate this effect on the full public tree and to test whether MNM rates differ across lineages and time.
