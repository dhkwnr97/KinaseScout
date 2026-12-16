# KinaseScout 0.4.0 | Do measured profiles improve the shortlist?

**Keep `square_blend` as the default.** For one additional hit, the experimental stack rescued six cases and lost five in the fixed PKIS1 replay. It lost more cases than it rescued when entire author-defined chemical series were held out. A change in ranking alone does not demonstrate improved discovery.

[Scoring and inference](METHODS.md) · [Aggregate results and input hashes](results.json) · [Replay script](reproduce.py) · [Previous study](../v0.3.1/BAYES_RESULTS.md)

## What a researcher sees

The report separates chemical similarity from co-activity and shows each selected assay's rank under the default. The JSON plan lists additions and removals in selection order. The optional `anchor_stack` view expands each row into signed observation terms. The `twin` view shows a smoothed profile hit rate. Both use inhibition below the 90% cutoff.

For example, in a retrospective case with PKIS1 ID `11959682`, disclose only the processed AKT2 value of 91.13% at 1 µM. AKT3 moves from rank 2 to 1 and AKT1 from 4 to 2 under the stack. All five assays stay in the batch. The example illustrates how to read a report. It does not estimate performance.

Run these commands in a new checkout with Python 3.11 or later.

```sh
python -m pip install ".[bayes]"
kinasescout fetch --dest reference
kinasescout init --reference reference --reference-id 11959682 --input cases/example
```

Append this single row below the header of `cases/example/observations.csv`.

```csv
query,AKT2,1,91.13,PKIS1-processed,1
```

```sh
kinasescout run --reference reference --input cases/example --out runs
kinasescout run --reference reference --input cases/example --policy anchor_stack --out runs
kinasescout run --reference reference --input cases/example --policy twin --out runs
```

Read `effective_policy` and `fallback_reason` first. Without disclosures or with constant reference values across all disclosed assays, the comparison returns the default. The stack also falls back for inadequate groups, uninformative labels, solver failure or an inactive channel. The profile kernel falls back for negligible support. Abstention still takes precedence. Binary references do not support either option. Each explicit policy has its own inspection ID. Use the same policy and `--expected-id` on the subsequent run.

## Comparison with the released 0.3.1 wheel

The baseline wheel SHA-256 was `463b0d7dfcf4281d61d70e731994fe7a2113ba5532c865e0e83f9584e597519b`. Across all 366 fixed cases, the ordered default lists, CSV hashes and case IDs matched. Each replay discloses five training-prevalence leaders and selects up to five additional assays. A success is a compound with at least one additional hit. Three rows below reuse PKIS1 and must stay separate.

| PKIS1 split | All / eligible | Default successes | Stack successes (wins/losses) | Twin successes (wins/losses) |
|---|---:|---:|---:|---:|
| Supplied similarities, 0.60 components | 366 / 131 | 90 | 91 (6/5) | 88 (2/4) |
| Audited author series, supplied similarities | 323 / 113 | 43 | 38 (6/11) | 39 (0/4) |
| Audited author series, rebuilt Morgan | 323 / 113 | 41 | 37 (5/9) | 36 (0/5) |

In the first row the default yield is 24.59% and conditional Hit@5 is 68.70%. The stack reaches 24.86% and 69.47%. Its paired yield difference is +0.27 percentage points (95% group Bayesian interval −1.69 to +2.22). Its conditional difference is +0.76 points (−4.60 to +6.22). The stack changes 207 sets, yet only 11 binary outcomes differ. Twin changes 134 sets and six outcomes. Eligibility is known only after revealing every candidate outcome. Overall yield is the more direct planning quantity.

## Exploratory panel sensitivity

These are within-panel replays on previously inspected data. They use connected components of the union of series edges and similarity edges at 0.60. This blocks indirect paths through other series. Different endpoints and concentrations remain separate. The labels below identify local analysis inputs. Only the pinned PKIS1 panel is supported for operational use.

| Input | Series definition | All / eligible | Groups | Default | Stack | Twin |
|---|---|---:|---:|---:|---:|---:|
| P1c · [PKIS1](https://pubmed.ncbi.nlm.nih.gov/26501955/) | Publication | 366 / 133 | 53 | 69 | 68 | 65 |
| P2F · [PKIS2](https://doi.org/10.1371/journal.pone.0181585.s004) | Author chemotype | 645 / 568 | 75 | 200 | 224 | 205 |
| P3s · RBC 0.5 µM | Generic scaffold | 178 / 79 | 127 | 61 | 62 | 61 |
| P4s · EMD 1 µM | Generic scaffold | 128 / 77 | 94 | 50 | 52 | 53 |
| P6 · [KiRHub](https://doi.org/10.1038/s41587-026-03090-8) | Generic scaffold | 92 / 80 | 80 | 56 | 61 | 57 |
| P7 · LINCS 10 µM | Generic scaffold | 89 / 82 | 74 | 70 | 71 | 70 |

PKIS2 uses full release rows, including development compounds. Multiple rows can represent one structure. The [KInhibition](https://pubmed.ncbi.nlm.nih.gov/30273912/) exports supply RBC, EMD and LINCS. Four unresolved LINCS structures were omitted. The KiRHub S4 input retains 385 complete columns and converts percent residual activity to a fraction inhibited by subtracting the fraction remaining from one. Binding displacement, enzyme inhibition and residual activity under different conditions are biologically distinct. Cross-panel assay identity and primary targets have not been harmonized. Structure checks using only the first InChIKey block cannot verify stereochemistry [as described by the InChI Trust](https://www.inchi-trust.org/technical-faq/).

Two additional complete blocks are stress tests only. KinomeMETA (P8) yielded 75/80/76 successes for default/stack/twin among 222 rows. DT-Kinase (P9) yielded 186/190/185 among 377 rows. Shared ChEMBL provenance, preferential selection of dense blocks, censoring and a potency-to-fraction proxy preclude counting these as independent single-dose measurements. A concentration lower bound implies an upper bound on potency. Substituting the boundary can exaggerate activity. Neither block enters the synthesis.

## What transfers to another panel?

The following model treats the six panels above as exchangeable and independent conditional on the population parameters. Shared compounds and different assays can violate those assumptions. The values are exploratory sensitivity estimates. No single-compound probability follows from this model.

| Contrast vs default | Mean change in points (95% interval) | Probability mean > 0 | New panel 95% predictive interval in points | Probability of losing > 2 points |
|---|---:|---:|---:|---:|
| Stack, all rows | +1.50 (−0.87, +4.25) | 91.1% | −3.97 to +7.45 | 6.6% |
| Stack, eligible | +2.43 (−0.94, +5.68) | 93.6% | −4.51 to +9.20 | 6.5% |
| Twin, all rows | +0.26 (−1.62, +2.49) | 58.9% | −4.15 to +5.08 | 9.8% |
| Twin, eligible | +0.31 (−2.80, +3.64) | 57.7% | −6.99 to +7.88 | 19.3% |

Removing PKIS2 reduces the stack's estimated mean conditional gain to +1.59 points. Removing PKIS1 raises it to +3.21. Halving and doubling the heterogeneity prior scale gives probabilities of a positive conditional mean of 94.5% and 93.3%. These are sensitivity checks. They do not bound the true effect.

The primary review screen requires at least 95% probability of a positive mean and at most 10% predictive probability of a loss greater than two points. Both are project choices. Neither method qualifies across the six panels. The software never switches policies on the basis of study results.

### Why no batch success probability?

A grouped diagnostic fitted to the default's five selections gives Brier scores of 0.1701 vs 0.1886 for a fold-specific constant on fixed PKIS1. Under author-series holdout the comparison narrows to 0.1170 vs 0.1179. Ten-bin calibration error reaches 0.122 on P6. These numbers use all held-out rows and apply only to the replay design. They do not validate a new user's arbitrary disclosures, budget or compound. Both probability fields remain null.

## Reproduce

```sh
kinasescout benchmark --reference reference --scenario fixed
kinasescout benchmark --reference reference --scenario bayes
python docs/v0.4/reproduce.py
```

The last command recomputes the six-panel synthesis, alternate priors and omitted-panel estimates from the published aggregates. The optional full replay requires the [audited PKIS1 source files](../v0.3/RESULTS.md), the chemistry extra and locally prepared panel matrices. Omit either optional flag to skip that part.

```sh
python docs/v0.4/reproduce.py --reference reference --audit tmp/audit --panels local-panels --out replay.json
```

For each panel ID above and P8/P9, supply `ID_X.npy` (complete response fractions), `ID_S.npy` (symmetric chemical similarity with a unit diagonal), `ID_rows.csv` (unique `row` plus `group`) and `ID_cols.csv` (unique `col`). Axes must already agree by position. Verify the input hashes against the aggregate file. The loader cannot detect a permutation from dimensions alone. Third-party matrices and individual outcomes are excluded from the distribution. Reconstructing those matrices from upstream releases is outside this script. Replays used Python 3.13, NumPy 2.5.5 and SciPy 1.18.1 with one OpenBLAS thread.
