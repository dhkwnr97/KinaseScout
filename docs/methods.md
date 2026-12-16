# Evidence and statistical methods

## v0.4 profile comparisons

The [paired evaluation](v0.4/README.md) covers the default, the constrained profile stack and the profile kernel. It separates prediction of future panel effects from uncertainty in a mean effect. Operational recommendations retain the existing default, exclusions and abstentions.

## v0.3 development decision

The [development experiment](v0.3/RESULTS.md) reproduces the [locked mathematical design](v0.3/02_Mathematical_design.md). The response is the indicator of one or more additional hits per compound. On 323 complete cases the denominator includes 210 compounds without an available hit. Bootstrap intervals resample entire author series. They quantify variation in fixed paired predictions and omit model-selection and retraining uncertainty.

Training-only frequencies determine the first five assays. The scorer receives only those query fractions, the training data and chemical similarities. Inner predictions exclude the entire inner series, including when all similarities vanish. The empirical covariance uses centered squared-activity errors. The correction solves a regularized system on observed, mapped indices. It clips only the corrected chemical component, then averages it with the original co-hit term. Unmapped candidates retain their original scores. Exactly matched masks isolate representation-specific effects. The extra all-target empirical control has broader coverage.

The kernel ridge control orders the direct prediction of squared activity. For the two scenario-weighted selectors the initial marginal is identical. Greedy coverage removes already covered training rows after each selection. Its submodular guarantee applies to this finite training objective. Actual held-out yield fell. Operational runs preserve the connected-component exclusion rule and prior abstentions. The release includes no approved candidate bundle. Explicit policy requests bind to the snapshot ID.

## Earlier versions

In [v0.2.0](v0.2/README.md), PKIS1 uses square_blend. Square each training inhibition fraction before averaging over the same neighbors, then average that score with co-hit. The binary toy and historical pilot retain their earlier policies. The original benchmark tables below describe v0.1.

## What decision does this support?

A researcher with limited assay capacity wants to detect at least one additional high-inhibition result among the eligible assays. Select a single batch before revealing further outcomes. This differs from estimating total selectivity with a [fixed mini-panel](https://pubmed.ncbi.nlm.nih.gov/29792797/) or selecting compounds for a new target in the [informer study](https://doi.org/10.1371/journal.pcbi.1006813). The contribution here is an auditable comparison of these batch decisions under chemical group holdout. No new ranking algorithm or clinical benefit is claimed.

The reference is the [processed PKIS1 dataset](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data), derived from the [Published Kinase Inhibitor Set](https://pubmed.ncbi.nlm.nih.gov/26501955/). The processed table contains 366 compounds. Reproducing the pilot removes the 32 assay names containing an underscore from 224 columns. This is a historical label filter. It excludes some complexes and aliases and cannot certify wild-type status. Each retained label identifies a source assay. It may describe a different construct from an assay with the same gene symbol in another panel.

The processed scores are fractions. A hit is an entry of at least 0.90. User input is percent inhibition at 1 µM in a compatible enzyme activity assay. The 90% cutoff defines this analysis only. Upstream preprocessing can conceal missing and out-of-range measurements. All benchmark conclusions concern the processed matrix. Single-dose inhibition depends on assay conditions. No conversion to affinity, binding free energy, cellular target engagement or toxicity is justified.

## Structural representation

- A PKIS1 ID uses the supplied ECFP4 Jaccard distances. Similarity is one minus distance. Both matrix axes are joined by compound ID. The IDs are opaque strings.
- A SMILES query uses [RDKit Morgan fingerprints](https://www.rdkit.org/docs/GettingStartedInPython.html) with radius 2, 2,048 bits and chirality enabled for both reference and query. The exact list of removable disconnected fragments is in [chemistry.py](../src/kinasescout/chemistry.py). Require one remaining carbon-containing component. Preserve its formal charge and supplied stereochemistry. Tautomer and protonation differences can change the result.
- A reconstruction check with RDKit 2026.09.3, radius 2, 1,024 bits and chirality disabled matched 299 of 366 upstream fingerprints using the supplied unmodified SMILES. The other 67 included a separate `Cl` fragment. The supplied fingerprints themselves reproduced the distance table to within $5\times10^{-13}$. The two representations are kept separate.

Join compounds with Tanimoto similarity at least 0.60, allowing $10^{-11}$ for rounding. Exclude every reference component linked to the query before estimating frequencies or taking neighbors. This conservative rule also excludes close analogues during routine inference. The maximum reported similarity is measured **after** exclusion. A positive score does not establish applicability to a new chemical series.

## Policies

Let $y_{rj}$ denote the binary outcome for reference compound $r$ and assay $j$. Let $p_j$ be the training prevalence. Remove unavailable, already measured and declared primary-target assays from the candidate set. Reference labels for training must be complete. Disclosed technical replicates from one source are summarized by their median. Crossing the threshold triggers a warning.

For the five closest remaining compounds with positive similarity $s_r$, the neighbor score is

$$
q_j^{\mathrm{NN}}=\frac{\sum_{r\in N_5} s_r y_{rj}}{\sum_{r\in N_5}s_r}.
$$

For each observed positive $a$, let $n_a$ count training positives for $a$ and $c_{aj}$ count joint positives for $a$ and $j$. The co-hit score averages the following smoothed estimates over the observed positives.

$$
q_{aj}^{\mathrm{co}}=\frac{c_{aj}+p_j}{n_a+1}.
$$

When no positive is disclosed, co-hit uses prevalence. The legacy binary blend is the arithmetic mean of neighbor and co-hit. Negative observations remove candidates but do not otherwise modify the blend. The independent coverage comparator uses both signs. For a training profile, let $d_r$ denote its fraction of disagreements with the observed binary labels, or zero for an empty observation set. Normalize $s_r\exp(-2d_r)$ over all training profiles to obtain weights $w_r$. Starting with the empty set, add the assay giving the largest increase in

$$
F(S)=\sum_r w_r\,\mathbf{1}\!\left\{\sum_{j\in S}y_{rj}>0\right\}.
$$

Only newly covered profiles increase the objective. This gives diminishing returns for fixed nonnegative weights and equal costs. The guarantee concerns the reference objective. A gain cannot quantify prospective success. Use blend score and then assay ID for coverage ties. Routine rankings break other ties by assay ID. Tied neighbors use compound ID. With no positive structural support, routine inference abstains. The optional minimum similarity threshold also applies after exclusion.

## Retrospective benchmark

For $u$ candidates with $h$ positives, the exact probability of a hit in $k$ uniform draws without replacement is

$$
1-\frac{\binom{u-h}{k}}{\binom{u}{k}}.
$$

For a compound with at least one positive still available, Hit@5 measures whether the chosen five contain any positive. Yield includes every evaluated compound, even those with no remaining positive. A zero conditional denominator gives an undefined estimate. Comparisons use 10,000 paired bootstrap resamples of eligible structural groups, seed 20261212. Each draw sums compound-level differences over sampled groups and divides by the number of sampled compounds. The 2.5th and 97.5th percentiles describe uncertainty for fixed predictions. They omit refitting uncertainty and can be unstable with few discordant cases.

### Historical replay (P0)

Of 366 compounds, 222 had no positives, 67 had one and 77 had multiple. Cycle through each positive of the last 77 as the sole known result. Average over these masks within compound before averaging over compounds. This gives 363 masks and 77 evaluation units. P0 assumes knowledge of one positive. Its identity does not establish a primary target. P0 retains original compound order for tied neighbors and uses training prevalence followed by source assay order for tied scores. The coverage comparator uses blend followed by source order.

| Similarity cutoff | Groups, all / evaluated | Random | Prevalence | Neighbor | Co-hit | Blend | Coverage |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.60 | 126 / 43 | 9.13% | 38.95% | 66.41% | 64.74% | 72.33% | 61.06% |
| 0.50 | 67 / 25 | 9.13% | 37.91% | 45.10% | 44.76% | 46.06% | 42.96% |

Blend minus neighbor was +5.92 percentage points at 0.60 (95% interval −2.49 to +16.06, 11 better, 9 worse, 57 tied). At 0.50 it was +0.96 points (−6.46 to +9.67, 16 better, 18 worse, 43 tied). The lower cutoff connects more compounds and removes more close neighbors.

### Five observations chosen without query outcomes

For every compound, choose the five highest-prevalence assays from its training fold, disclose their measured results, then select five of the remaining 187 using routine tie rules. There is no designated primary target. Both simulations use a 0.60 split and the same 366 development compounds. The molecular representation changes groups, the disclosed assays and the eligible denominator.

| Representation | Eligible compounds / groups | Blend Hit@5 | Neighbor Hit@5 | Blend yield | Better / worse / tied |
| --- | --- | --- | --- | --- | --- |
| Supplied distances | 131 / 57 | 70/131 (53.44%) | 66/131 (50.38%) | 70/366 (19.13%) | 4 / 0 / 127 |
| Rebuilt Morgan | 133 / 56 | 70/133 (52.63%) | 67/133 (50.38%) | 70/366 (19.13%) | 6 / 3 / 124 |

The respective conditional differences were +3.05 points (95% interval +0.67 to +6.67) and +2.26 points (−2.38 to +7.51). Only four outcomes differed in the first comparison. Resampling those observations cannot generate a loss that never occurred in the sample. Both analyses are exploratory. Independent validation would require compatible concentrations, endpoints, constructs, primary-target evidence and exclusion of overlapping chemical series. These results establish neither superiority nor expected savings.
