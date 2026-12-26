# Public pocket screen for v0.5

This retrospective analysis tests whether pocket sequence identity helps predict at least one additional hit among five fixed recommendations. It does not change the ranking, estimate a per-kinase probability or evaluate external validation data.

## Phase 02 evidence grades

[All 44 decisions](construct_grades.csv) link to the [source audit](CONSTRUCT_AUDIT.md) by assay ID. Grades describe the best available evidence. They do not grant structural eligibility.

| Grade | Rows | Evidence required |
|---|---:|---|
| A | 0 | Historical product and exact lot linked to verified construct |
| B | 1 | Multiple matching certificates for the same product with consistent sequence but unresolved exact lot. AKT2 only |
| C | 17 | A human experimental KLIFS entry matches the reference pocket at all 85 positions and the ordered residues occur in the annotated UniProt kinase domain |
| D | 26 | Target-level evidence without a qualifying complete pocket in this screen. Some rows retain catalog details |

AKT1 is C. Merck cannot provide the requested certificate according to the user. The earlier AKT coordinate checks remain separate. For other C rows the comparison uses KLIFS annotations. The ordered-domain check is a consistency test and cannot uniquely locate each residue. Neither test establishes lot, activation state, absence of mutations elsewhere or independent review. Missing or ambiguous IDs, unresolved variants and incomplete pockets cannot enter the proxy calculation.

The [KLIFS API](https://klifs.net/swagger/) returned 8,573 human structure records across 4,289 distinct PDB IDs. Alternative chains and conformations are not independent observations. The CSV gives a deterministic example with the smallest matching structure ID. No activity, ligand label or compound identity entered the template screen. Availability reflects the current snapshot, which can include structures deposited after the historical assays. It cannot establish temporal generalization.

## Phase 04 design

The grade audit covers 44 assays. The exploratory models screen the full panel with the same complete-pocket rule on KLIFS ID and sequence. 100/192 assays have an exact public pocket match. The 148 assays outside the review queue have no A–D grade. No proxy enters the frozen atlas. Restricting both ends to the review queue would leave no D1 comparisons because the training-selected disclosures are KIT and PLK1.

All three models extend the previous family control with B2 priors, nested five-by-four grouped splits and the same five recommendations. Availability is the proportion of the five with a matched pocket for both the disclosure and candidate. Identity adds the maximum fraction of identical residues over the 85 positions among comparable pairs. Both positive and negative disclosures contribute. A single seeded within-family permutation of available sequences checks sensitivity to pocket assignment. Singleton families cannot move. This is a diagnostic, not a permutation significance test.

These are post-baseline proxies with no ligand contacts, geometric distances or fitted structural templates. They do not satisfy the original K1–K3 protocol. Fold-specific policies and feature scaling use training data. Each fold checks that changing undisclosed test measurements leaves the design unchanged. The stored raw fits encode absent similarity as zero alongside coverage. The decision table instead substitutes B2 for all three fits on eight unsupported lists and reports the other 315 separately. The counts with zero through five comparable recommendations were 8, 37, 67, 71, 89 and 51.

## Local reproduction

Use the [CPU study environment](LOCAL_RESULTS.md) from the repository root with src on PYTHONPATH. Keep the original 02 snapshots, including klifs-screen/urls.txt and the numbered JSON responses. Source hashes are recorded by query URL in each extension.json. The scope field describes the shared family features. The mode field identifies each additional term.

```powershell
$study = '.venv-v05-study/Scripts/python.exe'
$base = 'runs/v0.5/04'
$ref = 'data/raw/informers-1.0.2/data'
& $study docs/v0.5/pocket_screen.py
foreach ($mode in 'availability','identity','shuffle') {
    & $study docs/v0.5/family_control.py "$base/20261218T0044Z" runs/v0.5/02/akt-pilot $ref "$base/proxy-$mode" $mode
}
& $study docs/v0.5/compare_pockets.py $base $ref "$base/pocket_comparison.json"
```

Use a fresh output root containing the frozen baseline for reruns. Model directories and the comparison file must be new. Local artifacts are excluded from version control.


## Results and decision

52 of 323 D1 lists had another hit. All 52 were among the 315 supported lists. Recommendations were identical by design. These metrics evaluate probability error only. Lower values are better.

| Model | All Brier | All log loss | Supported Brier | Supported log loss | All calibration slope |
|---|---:|---:|---:|---:|---:|
| B0 | 0.141703 | 0.474936 | 0.144821 | 0.483317 | -1.011 |
| B2 | 0.135871 | 0.466213 | 0.138838 | 0.474537 | 0.376 |
| Family plus availability | 0.132158 | 0.447895 | 0.135031 | 0.455754 | 0.682 |
| Add pocket identity | 0.133185 | 0.453154 | 0.136084 | 0.461147 | 0.638 |
| Shuffle pocket assignments | 0.133787 | 0.457574 | 0.136701 | 0.465679 | 0.600 |

Differences below subtract each control from identity. The 95% intervals use 2,000 paired resamples of 29 chemical series with fixed predictions. They omit refitting, model selection and permutation uncertainty.

| Control | All Brier difference | 95% interval |
|---|---:|---|
| B0 | -0.008517 | [-0.024924, 0.004229] |
| B2 | -0.002685 | [-0.008038, 0.001504] |
| Family plus availability | +0.001027 | [0.000257, 0.002081] |
| Shuffled | -0.000601 | [-0.001228, -0.000107] |

The shuffle changed maximum identity on 260 lists. Beating one shuffle does not establish a mechanism. Adding identity worsened error relative to the matched availability control, including on supported lists (+0.001053, interval [0.000263, 0.002144]). Availability alone improved the point estimate over B2 but its paired interval includes zero ([-0.009424, 0.000538]). Public structure coverage can reflect research intensity. The association is not a causal effect.

All 15 fits passed with zero divergences, maximum R-hat below 1.00558, minimum bulk ESS above 884 and minimum tail ESS above 1003. The local runs/v0.5/04/pocket_comparison.json includes deciles, paired analyses and leave-one-series-out sensitivity of fixed losses.

**Decision.** No promotion. The B0 improvement target cleared 0.005 at the point estimate but failed the upper-bound requirement. The comparison against B2 also failed. Retain the v0.4 ranking and withhold numeric probabilities. Confirmatory K1–K3 remain NOT_ESTIMABLE. This decision closes the exploratory question for this specification only. Independent review, Phase 09 approval and Phase 10–11 release checks remain separate.
