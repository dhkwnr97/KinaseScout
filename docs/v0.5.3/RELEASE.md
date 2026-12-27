# KinaseScout v0.5.3 Research Preview

**Keep the existing R0 ranking (`square_blend`).** This release adds two reproducible benchmarks and an offline replay of the frozen v0.6 selector. It leaves the deployed shortlist, eligibility rules and probability hold unchanged. The challenger rescued three compounds and lost fourteen previous successes. All five promotion criteria failed.

## Primary result

We replayed the previously examined PKIS1 development cohort. The fixed subset contains 323 of 366 compounds and 192 enzyme assays. The remaining 43 compounds lacked audited group assignments. D1 discloses one result from the most frequently positive assay in each outer training set (KIT or PLK1). Each policy then ranks five other assays. A success requires at least one additional assay with inhibition ≥90% at 1 µM. Costs count follow-ups only.

| Measure | R0 | Research selector |
|---|---:|---:|
| Compounds with a hit by rank 1 / 3 / 5 | 22 / 47 / 52 | 19 / 33 / 41 |
| Hit@5 over all compounds | 52/323 (16.10%) | 41/323 (12.69%) |
| Hit@5 with a remaining positive | 52/122 (42.62%) | 41/122 (33.61%) |
| Positive compound–assay pairs recovered | 70/330 | 57/330 |
| Assays through first hit or budget exhaustion | 1,459 | 1,498 |
| Assays when testing all five | 1,615 | 1,615 |

Of 271 R0 failures, 201 had no remaining positive in this panel. Ranking could address at most the other 70. The selector lost 14/52 successful compounds (26.92%). At the assay level it retained 50 of the original 70 pairs, lost 20 and added seven. All queries had positive similarity support. There were zero runtime fallbacks and zero final selections of R0 in the primary replay. Probabilities stayed withheld for all 323.

**The 2% failure region remains unresolved.** Among 51 compounds with a remaining positive and <50% maximum inhibition on those positive assays across their five nearest training neighbors, each policy found 1/51 (1.96%). The selector gained one case and lost the original one. Membership depends on hidden positives and can only be diagnosed after evaluation. A deployable but different diagnostic, maximum similarity <0.30, yielded 26/204 R0 successes versus 26/119 at or above 0.30.

## Statistical checks

The split keeps 29 connected components intact across five outer folds. Components link author series, shared parent connectivity and chiral Morgan similarity ≥0.60. The selector uses four inner folds and three further folds for residuals. Ten thousand paired component bootstrap draws (PCG64 seed 60601, ratio of totals) gave a 95% percentile interval of 9.85–23.32% for R0 and −8.58 to 0.00 percentage points for the selector minus R0 (estimate −3.41 points). These intervals condition on fixed predictions and omit refitting uncertainty. Equal weighting of components gave −2.54 points. Removing any single component left a net loss of 4–12 cases.

| Promotion criterion | Observed | Decision |
|---|---|---|
| At least seven net gains and positive equal-component difference | −11 and −2.54 points | Fail |
| Zero observed case losses | 14 | Fail |
| At most one point lost at each early cutoff | −0.93 at rank 1, −4.33 at rank 3 | Fail |
| No extra sequential tests | 39 more | Fail |
| Positive net on ≥8/10 reallocations and no negative leave-one-out net | 3/10 and 0/29 nonnegative | Fail |

Refitting the entire selector for seeds 60601–60610 yielded net changes of −2, +3, −3, −3, −5, −1, +2, −6, −4 and +4. R0 found 36–47 compounds in these reallocations, below the primary 52. The absolute rate is split-sensitive. These reuses of the same compounds provide no independent confirmation.

## Sensitivity analyses

| Chemical grouping threshold | 0.50 | 0.60 | 0.70 |
|---|---:|---:|---:|
| Supplied distance, choose D1 again | 31 | 52 | 44 |
| Supplied distance, preserve original D1 | 38 | 52 | 51 |
| Always disclose KIT | 31 | 45 | 44 |
| Always disclose PLK1 | 39 | 52 | 54 |
| Chiral Morgan from SMILES, choose D1 again | 34 | 50 | 44 |

All cells count successful compounds out of 323. Each alternate split changed the disclosure for 65 compounds. At 0.50, changing training membership with disclosure held fixed cost 14 hits, then reselecting the disclosure cost seven more. At 0.70 the corresponding changes were −1 and −7. This decomposition depends on the order of changes. Transporting a disclosure across splits is a retrospective diagnostic.

* With supplied distances and the primary grouping, disclosing zero, one or five training-prevalence assays yielded 54, 52 or 40 successes out of 323. These masks change which positives remain. The historical 366-compound D5 protocol uses a different split. Prespecifying EGFR gave 50/323. Real investigator-selected observations remain untested.
* For D1+, we simulated screening five assays, kept the first positive in training-prevalence order and excluded all five from follow-up. Only 44 compounds qualified. D1+ and full D5 each found 14/44 on that subset. Comparing this enriched fraction directly to 52/323 would introduce selection bias.
* A service-like ID simulation kept D1 fixed and excluded similarity-linked components alone. It scored 83/323. For 308 queries the training set retained a member of the same broader research component (82/308 versus grouped 51/308). Both methods found 1/15 in the remaining small subset. The service figure cannot estimate transfer to unseen chemical series.

## Reproduction and validation

From the tagged repository, use Python 3.13 and the locked environment. Set BLAS and OpenMP threads to one per worker. Choose an unused output path for the nested replay.

```sh
uv sync --locked --all-extras --group study
uv run --no-sync kinasescout fetch --dest data/raw/informers-1.0.2/data
uv run --no-sync kinasescout benchmark --reference data/raw/informers-1.0.2/data --scenario robustness
uv run --no-sync kinasescout benchmark --reference data/raw/informers-1.0.2/data --scenario robustness-morgan
uv run --no-sync python docs/v0.5.3/nested.py --reference data/raw/informers-1.0.2/data --workers 4 --out replay.json
uv run --no-sync pytest -q -rs
```

The [study directory](https://github.com/dhkwnr97/KinaseScout/tree/v0.5.3/docs/v0.5.3) includes the retrospective plan, scripts and aggregate outputs (`supplied.json`, `morgan.json`, `comparison.json`). The packaged group table contains zero-based reference row positions and three frozen component assignments. The public replay uses placeholder fields for unused low-dose and diagnostic controls. A separate local replay used aligned 0.1 µM data and diagnostics. Inverting hidden outcomes, deleting or randomizing held-out low-dose values and shuffling diagnostics left the checked predictions unchanged. Both replays produced identical aggregate JSON. The disclosure and ordered top-five digests matched the original research implementation on all 11 splits.

Local project and research tests passed (145 passed, three skipped for optional Torch and Windows symlink permissions, one workbook extension warning). The nested replay runs separately from the standard test suite. No independent dataset, prospective experiment or new biochemical measurement was used. Enzyme inhibition at a single concentration does not establish affinity, binding mechanism, cellular activity or clinical safety.

The clean Windows wheel passed 131 product tests with four skips, including the local-only audit. Its two benchmark reports matched the released JSON. [Candidate CI](https://github.com/dhkwnr97/KinaseScout/actions/runs/52117115582) passed 132 product tests with three skips and seven structural checks with two skips on each of Ubuntu (Python 3.11) and Windows (Python 3.13). Both Bayesian checks passed on Windows. The suites overlap.

## Data provenance

See the [original PKIS study](https://doi.org/10.1038/nbt.3374), the [pinned public inputs](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data) and the [earlier cohort audit](https://github.com/dhkwnr97/KinaseScout/blob/v0.5.3/docs/v0.5/LOCAL_RESULTS.md). The software license applies to the code. Refer to the original providers for data terms.
