# Clustering of Same-Branch Substitutions on the SARS-CoV-2 Phylogeny as Evidence of Multi-Nucleotide Mutations

Jade Cruz
Russ Corbett-Detig Lab, University of California, Santa Cruz
Original Investigation · Genomics

---

## Key Points

**Question** Do substitutions that occur on the same branch of the SARS-CoV-2 phylogeny sit closer together than chance would predict, as expected if some arise as multi-nucleotide mutations (MNMs)?

**Findings** In the original analysis, nearest-neighbor distances between same-branch substitutions differed from a branch-permutation null (Kolmogorov-Smirnov *P* < .05), with an excess of very close pairs. The updated pipeline adds observed-to-expected effect sizes and a stricter null. On simulated data, it detected planted MNMs (19.8-fold excess within 10 bp; *P* = .005) and showed no excess when none were present (ratio, 0.74-1.16). On a real tree of 422 early SARS-CoV-2 genomes, same-branch substitutions within 5 bp were 9.6 times more common than expected (*P* = .001), including the known GGG→AAC change at positions 28881-28883.

**Meaning** Some nearby SARS-CoV-2 substitutions are likely not independent events. The validated pipeline can now measure the size of this effect on the full public phylogeny.

---

## Abstract

**Importance** Most models of molecular evolution assume each nucleotide substitution happens independently. MNMs are 2 or more nearby substitutions created in a single event, and they violate that assumption. If MNMs are common, they can bias estimates of selection and mutation rates and speed up adaptation.

**Objective** To review evidence on the frequency and mechanisms of MNMs, test whether same-branch substitutions on the SARS-CoV-2 phylogeny cluster more closely than expected by chance, and build a reproducible pipeline that reports effect sizes.

**Design, Setting, and Participants** A literature review combined with a computational study of the public SARS-CoV-2 mutation-annotated tree built by the UShER project, analyzed with Big Tree Explorer (BTE). The pipeline was validated on simulated phylogenies with and without planted MNMs and then applied to a real tree of 422 SARS-CoV-2 genomes from the UShER test data, with substitutions placed on branches by parsimony.

**Exposures** Placement of substitutions on the same branch.

**Main Outcomes and Measures** The distance in base pairs from each substitution to the nearest other substitution on the same branch. These were compared with a permutation null that reassigns substitutions to branches while keeping each branch's mutation count fixed (200 permutations), with an optional stricter version that also keeps substitution type fixed. Outcomes were reported as observed-to-expected counts within 1, 2, 5, 10, 20 and 50 bp, permutation *P* values and a 2-sample Kolmogorov-Smirnov (KS) test.

**Results** Across eukaryotes, the literature indicates that MNMs account for 2% to 16% of substitutions (average, about 3%). In the original SARS-CoV-2 analysis, observed nearest-neighbor distances differed significantly from the permutation null (KS *P* < .05), and the difference was concentrated at short distances. In validation on 12 140 simulated branches with 3% carrying a planted MNM, the pipeline found 1176 substitutions with a same-branch neighbor within 10 bp, compared with 59.4 expected (19.8-fold; permutation *P* = .005). Results under the substitution-type-stratified null were nearly identical (19.6-fold). In simulations without MNMs, observed-to-expected ratios were 0.74 to 1.16, and all permutation *P* values were above .38. On the real 422-genome tree (500 substitutions on 283 branches), 20 substitutions had a same-branch neighbor within 5 bp, compared with 2.1 expected (9.6-fold; *P* = .001; KS *P* = .29). The excess remained after masking the genome ends (6.4-fold) and under the substitution-type null (7.3-fold), and was smaller and less certain on internal branches only (4.4-fold; *P* = .05).

**Conclusions and Relevance** Same-branch SARS-CoV-2 substitutions show an excess of close pairs, consistent with MNMs or mutational hotspots. The pipeline is calibrated and sensitive, it confirms the excess on a real tree, and it is ready to estimate the size of this effect on the full public phylogeny and to test whether MNM rates change over time.

---

## Introduction

Mutation is one of the most basic processes in biology. The most commonly studied form is the single-nucleotide substitution, a change at one position in a DNA or RNA sequence caused by replication errors or environmental damage. Single-nucleotide substitutions are usually modeled as independent events, and their rates are relatively stable within species and lineages.¹ They are only one part of genetic variation, though, and much less is known about multi-nucleotide mutations (MNMs).

MNMs are mutations involving 2 or more nucleotides close together in a genome that arise in a single event. Unlike single-nucleotide substitutions, they are generally not independent.² They tend to cluster because of mutational hotspots, error-prone polymerases and other mutagenic conditions. When several substitutions occur close together, this challenges the assumption that mutations happen one at a time. It can also mimic signals that are usually read as evidence of natural selection or adaptive evolution.³,⁴ MNMs can form through transient hypermutation, transcription or translation errors, and DNA damage.⁵

MNMs matter because clustered changes can alter coding sequences and regulatory regions in ways single changes cannot. They can also act as a signal of evolutionary pressure. A central open question is whether MNM rates change over time within lineages. If they do, that could reflect adaptive responses or shifts in mutational mechanisms. If they are stable, that would point to a more intrinsic, conserved process.

SARS-CoV-2 offers an unusual opportunity to study this. It has a high mutation rate driven by error-prone replication,⁶ and it has the largest phylogeny ever assembled: millions of genomes, with every substitution placed on a specific branch. What makes this setting powerful is that it allows a direct test of whether substitutions on the same branch, which arose in the same stretch of evolutionary time, are closer together than they would be by chance.

This study had 3 goals. First, review theoretical and empirical evidence on how often MNMs occur and why. Second, test for clustering of same-branch substitutions on the SARS-CoV-2 phylogeny. Third, build the analysis as a reproducible pipeline that reports *how much* clustering there is, not only whether it is statistically significant.

## Background: Evidence on MNM Frequency and Mechanisms

### Theoretical Perspectives
Wright described genetic variation as a "field of possible gene combinations" shaped by mutation and introduced the idea of an adaptive landscape, in which different genotypes have different fitness and populations move toward fitness peaks.⁷ That framework was built around single mutations. MNMs add complexity: by changing several positions at once, they can let a population jump past intermediate genotypes that might be less fit, reaching a new peak faster than gradual single-nucleotide changes would allow.⁸

Hodgkinson and Eyre-Walker proposed 2 models to explain an excess of triallelic sites (positions with 3 alleles) in human populations.⁹ In the recombination model, one mutation prompts another, occasionally through recombination. In the simultaneous mutation model, 2 mutations occur within a single DNA duplex at the same time. Phylogenetic analysis of human haplotypes showed that minor alleles at triallelic sites tended to occur on the same genetic background, and there was no correlation between recombination rate and triallelic sites. Both results favor simultaneous mutation. Even small clusters of single-nucleotide polymorphisms are distributed non-randomly, which further suggests that mutations in some regions share underlying causes.¹⁰ Together, these findings raise the possibility that MNM rates are not constant but vary with local genomic context and mutational activity.

### Empirical Estimates
Schrider and colleagues provided some of the strongest direct evidence.¹¹ Using mutation-accumulation experiments, which weaken natural selection so that new mutations can be observed directly, in yeast, *Caenorhabditis elegans*, *Arabidopsis thaliana* and *Drosophila melanogaster*,¹²⁻¹⁵ they found that closely spaced mutations are usually the result of MNMs. MNMs made up 2% to 16% of substitutions across studies (average, 3.39%). About half of possible MNMs fell within 4 bp of each other, and pairs of substitutions on the same lineage were significantly overrepresented at every distance up to 20 bp. The same study estimated that 16.8% of substitution pairs within 20 bp arose from a single multi-nucleotide event. Certain double substitutions, such as CA→TG, occurred far more often than others.

Other work supports these estimates. Averof and colleagues found that simultaneous double-nucleotide substitutions occur more often than expected by the coincidence of 2 single changes, at roughly 0.1 to 0.12 per site per billion years in protein-coding and noncoding sequences.¹⁶ Studies of de novo mutations in human families confirmed that multi-nucleotide events are a regular part of the mutation spectrum.¹⁷ In yeast, about 10% of mutations at the *CYC1* locus were multiple base-pair changes, most within 20 nucleotides of each other and arising as single events. The type of mutagen (for example, nitrogen mustard or ultraviolet light) influenced which patterns appeared.¹⁸ Proposed mechanisms include strand misalignment during replication or repair and error-prone polymerases.¹⁹,²⁰

### Evolutionary Consequences
MNMs can change the pace of adaptation. Theoretical work shows that in small populations, where genetic drift slows the spread of single beneficial mutations, MNMs can reduce the waiting time for complex adaptations that need several linked changes.²¹,²² Bacteria can also tune their mutation rates under lethal stress, which allows faster adaptation.⁸ Together, this evidence suggests MNMs are a dynamic part of genome evolution rather than a rare curiosity.

## Methods

### Data
The public SARS-CoV-2 mutation-annotated tree from the UShER project labels each branch with the substitutions inferred to have occurred on it. Branch mutations were extracted with BTE,²³ which reads the tree and returns each node's mutations by genomic position and substitution type (for example, C>T). Analyses were limited to branches with at least 2 substitutions.

### Real Phylogeny
The pipeline was applied to the global SARS-CoV-2 tree distributed with the UShER test data: 422 genomes sampled in 2019 and 2020, with a variant call format (VCF) file of 423 variable sites and no missing genotypes.²⁵ Because this tree has tip labels but no branch mutations, substitutions were placed on branches with Fitch-Hartigan parsimony,²⁶,²⁷ the same principle UShER uses. For each site, a bottom-up pass gave every internal node the set of bases most consistent with its children, which handles nodes with more than 2 children. A top-down pass then assigned the root the reference base where possible and kept each child at its parent's base unless that base was not in the child's set, in which case a substitution was recorded on the branch above the child. Two sensitivity versions were run: one that excluded the low-quality genome ends (positions below 56 or above 29 803) and one that also kept only internal branches, which are shared by 2 or more genomes and are therefore less likely to carry sequencing errors. Each real-tree analysis used 1000 permutations.

### Distance Statistic
For each substitution, the distance was calculated in base pairs to the nearest other substitution on the same branch. SARS-CoV-2 has a linear genome of about 29.9 kb, so distances were measured along it without wrapping around. The original analysis treated the genome as circular, which is corrected here. In practice this changes very few distances.

### Permutation Null
To get the distances expected by chance, substitutions were randomly reassigned to branches while keeping the number of substitutions on each branch fixed. This keeps branch lengths and mutation burden the same and only breaks the link between a substitution and its branch-mates. Preserving branch counts matters because long branches naturally carry more substitutions and therefore more close pairs. A stricter version shuffled only within substitution type (eg, C>T, G>T), so that clustering driven by the mutation spectrum, such as APOBEC-associated C>T changes, is not mistaken for MNMs. Each simulated analysis used 200 permutations.

### Effect Sizes and Tests
For thresholds of 1, 2, 5, 10, 20 and 50 bp, the observed number of substitutions with a same-branch neighbor within that distance was compared with the mean expected under the null. One-sided permutation *P* values were (1 + number of permutations ≥ observed) / (1 + number of permutations). A 2-sample KS test is also reported for comparison with the original analysis. With hundreds of thousands of distances, the KS test is highly sensitive, which is why effect sizes are the primary outcome.

### Validation
Phylogenies of 20 000 branches were simulated with Poisson-distributed independent substitutions (mean, 2 per branch) at random positions; branches with fewer than 2 substitutions were then dropped. In the signal scenario, 3% of branches also received one MNM: a pair of substitutions 1 to 10 bp apart. In the null scenario, no MNMs were added. The signal scenario tests sensitivity, and the null scenario tests whether the method produces false positives.

Analyses used Python 3 (NumPy, pandas, SciPy and matplotlib) with unit tests in pytest. Code is in `src/mnm/analysis.py` and `scripts/`.

## Results

### Original Analysis
Observed nearest-neighbor distances differed significantly from the permutation null (KS *P* < .05). Density plots showed that the gap was concentrated at small distances: more same-branch substitutions sat a few bases apart than expected by chance. At larger distances, the observed and null distributions overlapped closely. This pattern points to a non-random, local process, such as MNMs or hotspots, rather than a general difference in where mutations fall.

### Pipeline Validation
With planted MNMs, the pipeline detected a strong excess of close pairs at every threshold (Table 1; Figure 1). The excess peaked at 10 bp (19.8-fold), which matches the planted 1- to 10-bp range, and fell off at larger distances as independent pairs began to dominate. With no MNMs, observed counts matched expectation at every threshold. The substitution-type-stratified null gave nearly identical results in both scenarios, as expected, since the simulated substitution types were random.

**Table 1. Observed vs Expected Same-Branch Neighbors in Simulated Phylogenies**

| Threshold, bp | Planted MNMs: observed / expected (ratio) | No MNMs: observed / expected (ratio) |
|---|---|---|
| ≤1 | 114 / 8.4 (13.6) | 8 / 8.3 (0.97) |
| ≤2 | 238 / 14.0 (17.1) | 16 / 13.8 (1.16) |
| ≤5 | 574 / 31.2 (18.4) | 24 / 30.4 (0.79) |
| ≤10 | 1176 / 59.4 (19.8) | 42 / 56.8 (0.74) |
| ≤20 | 1234 / 116.5 (10.6) | 112 / 111.7 (1.00) |
| ≤50 | 1369 / 285.3 (4.8) | 248 / 273.6 (0.91) |

Permutation *P* = .005 for all thresholds with planted MNMs and *P* > .38 for all thresholds without them.

![Figure 1](figures/simulated_obs_exp_ratio.png)
**Figure 1.** Observed-to-expected ratio of same-branch neighbors by distance threshold in simulated data with planted MNMs, under the plain and substitution-type-stratified nulls.

![Figure 2](figures/simulated_distance_distributions.png)
**Figure 2.** Cumulative distribution of nearest same-branch distances in simulated data with planted MNMs, compared with 1 permutation draw.

### Real Phylogeny
Parsimony placed 500 substitutions on 283 branches of the 422-genome tree, and 132 branches carried at least 2 substitutions. Same-branch substitutions sat much closer together than expected at every threshold (Table 2; Figure 3). Within 5 bp, 20 substitutions had a same-branch neighbor, compared with 2.1 expected (9.6-fold; *P* = .001). The substitution-type null gave smaller but still large excesses (4.6- to 7.3-fold; all *P* ≤ .002). In contrast, the KS test was not significant (*D* = 0.07; *P* = .29), because the excess involved only a few dozen of the 500 distances.

**Table 2. Observed vs Expected Same-Branch Neighbors on the Real 422-Genome Tree**

| Threshold, bp | All branches: observed / expected (ratio; *P*) | Genome ends masked | Internal branches only |
|---|---|---|---|
| ≤1 | 12 / 1.8 (6.8; .001) | 9 / 1.8 (5.0; .002) | 3 / 0.6 (5.0; .03) |
| ≤2 | 16 / 1.8 (8.7; .001) | 11 / 1.9 (5.9; .001) | 3 / 0.6 (4.7; .04) |
| ≤5 | 20 / 2.1 (9.6; .001) | 13 / 2.0 (6.4; .001) | 3 / 0.7 (4.4; .05) |
| ≤10 | 24 / 2.6 (9.1; .001) | 17 / 2.6 (6.5; .001) | 3 / 0.8 (3.6; .07) |
| ≤20 | 24 / 3.4 (7.0; .001) | 17 / 3.4 (5.1; .001) | 3 / 0.9 (3.2; .08) |
| ≤50 | 26 / 4.9 (5.4; .001) | 19 / 4.7 (4.0; .001) | 3 / 1.3 (2.4; .13) |

Ratios use the plain branch-permutation null with 1000 permutations.

The close pairs came from 12 branches. The clearest was an internal branch shared by 74 of the 422 genomes that carried G28881A, G28882A and G28883C. This 3-base change (GGG→AAC) produces the R203K/G204R change in the nucleocapsid protein and is a well-documented example of adjacent substitutions arising together.²⁸ The other 11 branches were tip branches belonging to single genomes. Three of them had pairs between positions 29 817 and 29 846, near the 3′ end of the genome, where sequencing quality is lower. Masking the genome ends removed those pairs and lowered the excess within 5 bp from 9.6-fold to 6.4-fold, but it remained significant. Keeping only internal branches left 130 substitutions on 84 branches, and the only close pair was the 28881-28883 change. That version still showed an excess at 1 to 5 bp (*P* = .03 to .05), but with so few internal branches it was not significant under the substitution-type null (*P* ≥ .10).

![Figure 3](figures/real_tree_obs_exp_ratio.png)
**Figure 3.** Observed-to-expected ratio of same-branch neighbors by distance threshold on the real 422-genome tree, under the plain and substitution-type-stratified nulls.

## Discussion

The original analysis found that same-branch substitutions on the SARS-CoV-2 phylogeny cluster at short distances, as expected if some arise as MNMs. The real-tree test confirms this pattern with an effect size: on 422 early genomes, close same-branch pairs were 5 to 10 times more common than chance predicts, and the clearest case was the known GGG→AAC change in the nucleocapsid gene. This agrees with evidence from eukaryotes, where MNMs make up a small but consistent share of substitutions and same-lineage pairs are overrepresented up to about 20 bp.¹¹ If similar clustering holds across the full SARS-CoV-2 tree, it would support the idea that MNM rates are not uniform but depend on local genomic or lineage-specific factors.

The original result relied on a KS test. With hundreds of thousands of distances, a KS test will flag almost any difference, so its *P* value alone says little about how large the effect is. The updated pipeline answers that question by reporting the observed-to-expected excess at each distance, which is directly interpretable: for example, "twice as many substitutions have a neighbor within 5 bp as chance predicts." Validation shows the pipeline is both sensitive and calibrated. It recovered planted MNMs at a 3% branch rate and produced no false signal when none were present. The real tree shows the reverse problem: with only 500 distances, the KS test missed an excess that the observed-to-expected counts detected clearly.

These findings matter beyond SARS-CoV-2. Many methods for detecting selection count substitutions as independent events. If some nearby changes arose together, treating them as separate can make a region look like it is under stronger selection than it is.³,⁴ MNMs may also help a virus reach combinations of changes that would be unlikely one step at a time, which bears on how quickly new variants can emerge.²¹

### Limitations
This study has several limitations. First, the permutation null does not account for mutational hotspots. Recurrent substitutions at fragile sites can cluster without a single multi-base event; a null that preserves each site's mutation frequency would separate the 2 explanations. Second, sequencing and consensus-calling artifacts, especially near amplicon boundaries, can look like adjacent substitutions. Using the masked tree and excluding known problem sites reduces this. Third, branch-level substitutions in a phylogeny are inferred, not observed, and placement errors could create or hide clusters. Fourth, the real tree is small. With 422 genomes, most close pairs fall on tip branches, which are the most exposed to sequencing errors, and there are too few internal branches to compare lineages. Fifth, the full public tree has not yet been analyzed with this pipeline.

### Future Directions
First, run the same code on the full public tree, which has millions of internal branches, with a site-frequency-preserving null. Second, examine whether clustered substitutions fall near nucleotide repeats, high-GC regions or other sequence motifs, and use χ² or Fisher exact tests to compare regions with high and low overlap.⁶,²⁴ Third, return to the original question by modeling the rate of close pairs over time and across Pango lineages, using a Poisson or negative binomial regression with total substitutions as an offset.

## Conclusions

Evidence from eukaryotes shows that MNMs are a consistent part of the mutation spectrum, and same-branch substitutions on the SARS-CoV-2 phylogeny cluster more closely than chance predicts. On a real tree of 422 genomes, the excess was 5- to 10-fold and included a known 3-base MNM. A validated, reproducible pipeline now makes it possible to estimate this effect on the full public tree and to test whether MNM rates differ across lineages and time.

---

## References

1. Albers PK, McVean G. Dating genomic variants and shared ancestry in population-scale sequencing data. *PLoS Biol*. 2020;18(1):e3000586. doi:10.1371/journal.pbio.3000586
2. Wakeley J, Nielsen R, Liu-Cordero SN, Ardlie K. The discovery of single-nucleotide polymorphisms—and inferences about human demographic history. *Am J Hum Genet*. 2001;69(6):1332-1347. doi:10.1086/324521
3. Gillespie JH, Langley CH. Are evolutionary rates really variable? *J Mol Evol*. 1979;13(1):27-34. doi:10.1007/BF01732751
4. Bazykin GA, et al. Positive selection at sites of multiple amino acid replacements since rat-mouse divergence. *Nature*. 2004;429(6991):558-562. doi:10.1038/nature02601
5. Ninio J. Transient mutators: a semiquantitative analysis of the influence of translation and transcription errors on mutation rates. *Genetics*. 1991;129(3):957-962. doi:10.1093/genetics/129.3.957
6. Amicone M, et al. Mutation rate of SARS-CoV-2 and emergence of mutators during experimental evolution. *Evol Med Public Health*. 2022;10(1):142-155. doi:10.1093/emph/eoac010
7. Wright S. The roles of mutation, inbreeding, crossbreeding and selection in evolution. *Proceedings of the Sixth International Congress of Genetics*. 1932;1:356-366.
8. Swings T, et al. Adaptive tuning of mutation rates allows fast response to lethal stress in *Escherichia coli*. *eLife*. 2017;6:e22939. doi:10.7554/eLife.22939
9. Hodgkinson A, Eyre-Walker A. Human triallelic sites: evidence for a new mutational mechanism? *Genetics*. 2010;184(1):233-241. doi:10.1534/genetics.109.110510
10. Amos W. Even small SNP clusters are non-randomly distributed: is this evidence of mutational non-independence? *Proc Biol Sci*. 2010;277(1686):1443-1449. doi:10.1098/rspb.2009.1757
11. Schrider DR, Hourmozdi JN, Hahn MW. Pervasive multinucleotide mutational events in eukaryotes. *Curr Biol*. 2011;21(12):1051-1054. doi:10.1016/j.cub.2011.05.013
12. Lynch M, et al. A genome-wide view of the spectrum of spontaneous mutations in yeast. *Proc Natl Acad Sci U S A*. 2008;105(27):9272-9277. doi:10.1073/pnas.0803466105
13. Denver DR, et al. A genome-wide view of *Caenorhabditis elegans* base-substitution mutation processes. *Proc Natl Acad Sci U S A*. 2009;106(38):16310-16314. doi:10.1073/pnas.0904895106
14. Ossowski S, et al. The rate and molecular spectrum of spontaneous mutations in *Arabidopsis thaliana*. *Science*. 2010;327(5961):92-94. doi:10.1126/science.1180677
15. Keightley PD, et al. Analysis of the genome sequences of three *Drosophila melanogaster* spontaneous mutation accumulation lines. *Genome Res*. 2009;19(7):1195-1201. doi:10.1101/gr.091231.109
16. Averof M, Rokas A, Wolfe KH, Sharp PM. Evidence for a high frequency of simultaneous double-nucleotide substitutions. *Science*. 2000;287(5456):1283-1286. doi:10.1126/science.287.5456.1283
17. Besenbacher S, et al. Multi-nucleotide de novo mutations in humans. *PLoS Genet*. 2016;12(11):e1006315. doi:10.1371/journal.pgen.1006315
18. Hampsey DM, Ernst JF, Stewart JW, Sherman F. Multiple base-pair mutations in yeast. *J Mol Biol*. 1988;201(3):471-486. doi:10.1016/0022-2836(88)90629-8
19. Kaplanis J, et al. Exome-wide assessment of the functional impact and pathogenicity of multinucleotide mutations. *Genome Res*. 2019;29(7):1047-1056. doi:10.1101/gr.239756.118
20. Chan K, Gordenin DA. Clusters of multiple mutations: incidence and molecular mechanisms. *Annu Rev Genet*. 2015;49:243-267. doi:10.1146/annurev-genet-112414-054714
21. Lynch M, Abegg A. The rate of establishment of complex adaptations. *Mol Biol Evol*. 2010;27(6):1404-1414. doi:10.1093/molbev/msq020
22. Desai MM, Fisher DS. Beneficial mutation-selection balance and the effect of linkage on positive selection. *Genetics*. 2007;176(3):1759-1798. doi:10.1534/genetics.106.067678
23. McBroome J. BTE documentation, version 0.6.0-alpha. 2022. Accessed December 10, 2024. https://jmcbroome.github.io/BTE/build/html/index.html
24. Ravi V, et al. SARS-CoV-2 variants of concern and variations within their genome architecture: does nucleotide distribution and mutation rate alter the functionality and evolution of the virus? *Viruses*. 2022;14(11):2499. doi:10.3390/v14112499
25. Turakhia Y, Thornlow B, Hinrichs AS, et al. Ultrafast Sample placement on Existing tRees (UShER) enables real-time phylogenetics for the SARS-CoV-2 pandemic. *Nat Genet*. 2021;53(6):809-816. doi:10.1038/s41588-021-00862-7
26. Fitch WM. Toward defining the course of evolution: minimum change for a specific tree topology. *Syst Zool*. 1971;20(4):406-416. doi:10.2307/2412116
27. Hartigan JA. Minimum mutation fits to a given tree. *Biometrics*. 1973;29(1):53-65. doi:10.2307/2529676
28. Leary S, Gaudieri S, Parker MD, et al. Generation of a novel SARS-CoV-2 sub-genomic RNA due to the R203K/G204R variant in nucleocapsid: homologous recombination has potential to change SARS-CoV-2 at both protein and RNA level. *Pathog Immun*. 2021;6(2):27-49. doi:10.20411/pai.v6i2.460
