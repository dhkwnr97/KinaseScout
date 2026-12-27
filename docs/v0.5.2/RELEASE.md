# KinaseScout 0.5.2 Research Preview

This release makes the experimental context of a recommendation inspectable. The default PKIS1 ranking remains `square_blend`. No structure, assay condition or catalog grade enters that score. Success probabilities remain withheld. This is a retrospective audit with no new independent cohort.

## What to inspect

For a pinned PKIS1 case, open report.html or read `assay_plan` in run.json, CLI or MCP output. The new `assay_context` maps each selected assay to its historical gene symbol, accession, ChEMBL assay, source row, reported conditions and a linkage method. The new `neighbors` lists up to five training references ordered by similarity, with inhibition percentages for each recommendation. These are the baseline neighbors, including when an optional comparison policy is selected. Read them alongside the existing score breakdown, training hit count and construct evidence. Toy or unverified panels do not receive PKIS1 annotations.

An optional local Python call, `kinasescout.chemistry.audit_structure(smiles)`, requires the chem extra. It returns the input, canonical isomeric SMILES, full and parent InChIKeys, connectivity block, removed components and an unassigned tetrahedral center count. Keep the output local for proprietary inputs. Only explicitly listed spectators are removed. Unknown mixtures are rejected. No tautomer selection, charge neutralization, stereo imputation or measurement pooling is performed. One explicit tartaric acid stereoisomer observed in source records is newly recognized as a spectator. Check the returned parent before using a mixture.

## Assay and protein evidence

All 192 reference assays have a unique heatmap column, condition row and ChEMBL assay ID. There are 168 normalized matches, four suffixed labels and 20 previously unresolved links. The latter comprise 17 explicit spelling expansions and three product-supported aliases (CK1a, LRRK2 and PKC.beta2). Rebuilds check the reference and workbook hashes before applying these rules. The local ledger retains the supplier, catalog, reported lot and control mean. The public crosswalk includes derived row links, conditions, historical symbols and negative-control SD.

| Assay | Accession | Row | ATP µM | Enzyme nM | Hours | Control SD, percentage points |
|---|---|---:|---:|---:|---:|---:|
| KIT | P10721 | 103 | 400 | 2 | 6 | 3.7 |
| PLK1 | P53350 | 181 | 15 | 5 | 3 | 3.6 |
| CLK2 | P49760 | 47 | 25 | 0.2 | 3 | 2.2 |
| EGFR | P00533 | 57 | 3 | 0.5 | 3 | 2 |
| ERBB4 | Q15303 | 69 | 15 | 1 | 10 | 4 |

The study describes a Nanosyn mobility-shift screen with one measurement per dose and nominal ATP near each enzyme's apparent Km. The workbook reports negative controls with n=192 per assay. Their dispersion does not quantify uncertainty for a particular inhibitor. We lack independently matched Km, substrate identity and competition mode for individual comparisons. We leave those inferences open. The application does not infer ATP/Km, IC50, Ki, residence time, binding free energy or cellular activity from single-dose inhibition.

The existing 44-assay construct review verified zero historical lots. The five examples above have condition evidence only. Accession, assay label and available pocket examples have distinct meanings. Unconfirmed isoform, mutation, domain boundaries, activation and partner fields remain null. A missing mutation field does not establish wild type. No new structural scoring was approved.

## Chemical and measurement audit

- The 366 reference structures map one-to-one to source records. Of these, 359 agree in full InChIKey and canonical parent notation, five have the same full key with different sulfur charge/bond notation, and two differ in salt stereochemistry. There were 85 structures with a removed component and nine retained parents with unassigned tetrahedral centers.
- For 70682205 / CHEMBL1909346 and 70696859 / CHEMBL1909348, the source specifies stereochemistry on tartaric acid while the reference omits it. The retained parent SMILES and keys agree. Keep the full forms distinct. Excluding both from training and evaluation with fixed folds gives 51/321 supplied and 49/321 Morgan. On the retained cases, removal changed 21 supplied lists and zero supplied hit outcomes.
- Across 369 workbook rows and 192 columns, 1 µM had 44 missing, 10,471 negative and 35 above-100 readings. At 0.1 µM these counts were 35, 14,316 and 12. We preserved the raw files, averaged matched duplicate rows and compared the clipped 1 µM reconstruction with the 323 eligible reference rows. All 62,016 cells matched within 1e-10 in fractional units, with zero 90% label disagreements. The lower dose was excluded from ranking.

## Fixed D1 outcome and sensitivity

One assay is disclosed using training prevalence. A hit requires at least one new ≥90% inhibition at 1 µM in five follow-ups. The primary result is 52/323 overall and 52/122 among compounds with at least one remaining positive. The public v0.5.1 regression digest covers all 191 undisclosed ranks per case. Historical D5 remains 90/366 on its separate split.

| Comparison with supplied D1 | Hits | Changed ordered lists | Gained / lost hits |
|---|---:|---:|---:|
| Supplied ECFP4 distances | 52 | 0 | 0 / 0 |
| Chiral Morgan, reference notation | 50 | 217 | 3 / 5 |
| Chiral Morgan, source notation | 50 | 217 | 3 / 5 |
| 89% training and disclosure labels | 52 | 54 | 0 / 0 |
| 91% training and disclosure labels | 52 | 68 | 0 / 0 |

With the same Morgan procedure on both sets of structures, 845 pairwise similarities differed, four lists changed and no success changed. Input notation alone does not explain the 217 differences. For label stress tests, the disclosed assay and scoring endpoint stayed fixed at the 90% definition. These perturbations are descriptive, with no estimated measurement-error distribution.

The primary split joins compounds sharing an author series, parent connectivity or chiral Morgan similarity ≥0.60. Five folds hold out whole components. Median nearest training similarities were 0.2763 supplied and 0.2667 Morgan, with no values ≥0.60 in either representation. Thresholds 0.50, 0.60 and 0.70 yielded 25, 29 and 31 groups, with 31, 52 and 44 supplied hits. Adding Murcko scaffold links to 0.60 retained 29 groups and 52 hits. Each alternate threshold changed the first disclosed assay in 65 cases. Training composition and disclosure changed together, so the differences cannot isolate the effect of chemical novelty. See docs/v0.5.2/sensitivity.json for all comparisons.

## Validation and reproduction

Local Windows, Python 3.13.18, NumPy 2.5.5. The combined product and local research suite passed 138 tests. Two optional Torch tests and one Windows symlink test were skipped. The read-only workbook audit emitted one openpyxl extension warning. A separate comparison against v0.5.1 found identical ranking CSV hashes, selections, decisions and input IDs across six ID cases, their six SMILES counterparts and the toy example. Assay plan comparisons excluded the two new descriptive fields.

Run from the release source tree with Python 3.11 or later.

```sh
uv sync --locked --all-extras
uv run --no-sync kinasescout fetch --dest data/raw/informers-1.0.2/data
uv run --no-sync pytest -q -rs tests/test_science.py tests/test_chemistry.py tests/test_release_051.py tests/test_policies.py
```

For the separate raw audit, supply the three files pinned in src/kinasescout/research/inputs.py under FILES. Choose a fresh output directory. These local ledgers contain original structures and source records. Do not distribute them with the wheel.

```sh
uv run --locked --all-extras --group audit python docs/v0.5.2/rebuild.py runs/v0.5.2/repeat
uv run --locked --all-extras python docs/v0.5.2/sensitivity.py runs/v0.5.2/repeat
```

Compare assays.csv with src/kinasescout/assays.csv and sensitivity.json with docs/v0.5.2/sensitivity.json. Roll back in a separate environment using the v0.5.1 wheel and reinspect original input files. The additional salt spelling may require manual review on rollback.

## Distribution audit

The derived crosswalk covers 192 assays and 190 unique UniProt accessions. LYN and PRKCB each have two splice assays. The 148 assays outside the original construct review remain ungraded. The five parent notation differences were 56603975, 57399800, 57403319, 24180608 and 44433171. RDKit 2026.09.3 was used for the local structure audit. Two runs produced identical sensitivity JSON (SHA-256 `135544956feb9097afd16d524065fc223d844d708e3fb1c6f7a11ee78cdf6d69`).

The clean Windows wheel passed the 41 focused tests above. Its full product run had 124 passes and four skips including the local-only data audit. A separate NumPy-only wheel installation returned PKC.eta, AKT3, IKKE, AKT1 and PRKX for reference 11959682 with no disclosures. All five had context and five reference neighbors. This is a software example with no outcome claim.

[Candidate GitHub Actions](https://github.com/dhkwnr97/KinaseScout/actions/runs/52057984693) passed on Ubuntu with Python 3.11 and Windows with Python 3.13. Each platform passed 125 product tests with three skips (Torch and local data), plus seven structural checks with two skips. Windows also passed both Bayesian checks. These runs overlap and should be reported separately.

## Sources

- [Elkins et al., PKIS screen and supplementary workbook 3](https://doi.org/10.1038/nbt.3374), particularly Assay and Panel information, HUGO names, HeatMap Stds and the two dose sheets.
- [Pinned informer data including the original ChEMBL records](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data). Consult the original providers' terms. The software license applies to the code.
- [Previously reviewed catalog links and evidence limits](https://github.com/dhkwnr97/KinaseScout/blob/v0.5.1/docs/v0.5/CONSTRUCT_AUDIT.md) and [LRRK2 product PV4873](https://www.thermofisher.com/proteins/product/Human-LRRK2-GST-Tag-Recombinant-Protein/PV4873).
