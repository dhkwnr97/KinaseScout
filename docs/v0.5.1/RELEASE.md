# KinaseScout 0.5.1 Research Preview

This patch checks assay identity before spending a follow-up slot. The PKIS1 default remains `square_blend`. Probabilities remain withheld. Scores rank assays for research use only.

## Migration

Reinspect each input. In panel.csv, keep the target ID equal to the generated assay ID, including case. The two supported splice groups also accept the following target labels.

| PKIS1 assay IDs | Additional target labels | Primary mask |
|---|---|---|
| LYNA, LYNB | LYN, P07948 | Both LYN assays |
| PKC.beta1, PKC.beta2 | PRKCB, P05771 | Both PRKCB assays |

A primary declaration requires a source and either a listed assay ID present in the catalog or a supported group label. Both splice assays are excluded when present. Their observations remain separate. The accession links come from docs/v0.5/construct_grades.csv and do not establish exact historical constructs. Correct unrecognized custom labels before rerunning. Never clear a known primary just to pass validation.

Selections can change for these corrected exclusions. The scoring formula and tie rules are unchanged. Generated HTML and MCP results include the same input ID as the CLI. Budgets from 1 to 192 are accepted. Budgets other than five generate `outside_hit_at_5_budget`. Do not transfer the five-test results to another budget.

## Verification against v0.5.0

Baseline commit `925c3532001e9defef3430a723c440c98807bddd`. The endpoint is at least one previously undisclosed PKIS1 assay with inhibition ≥90% at 1 µM among five recommendations. Historical replay uses the supplied ECFP4 distances. These results describe the same retrospective data used during development.

| Check | Expected and observed |
|---|---|
| D1, one disclosure, 29 groups, five folds | 52/323 overall (16.10%), 52/122 with a remaining positive (42.62%) |
| Disclosed assay and positive disclosures | KIT 258, PLK1 65, positive 14 |
| First hit at positions 1 through 5 | 22, 16, 9, 2, 3 |
| Stop at first hit, maximum five | 1,459 follow-ups |
| All 191 remaining ranks per compound | 323/323 ordered lists match the reference digest |
| D5, five disclosures, historical 0.60 split | 90/366 overall, 90/131 with a remaining positive |
| Separate service comparison | Identical ranking CSV hashes, selections, plans, input IDs and release decisions for four reference cases and the toy example |

D1 and D5 use different populations and disclosure rules. They cannot estimate improvement over one another. No independent validation or rescue of the low-support subgroup is claimed.

## Reproduce from the source tree

```sh
uv sync --locked --all-extras
uv run --no-sync kinasescout fetch --dest data/raw/informers-1.0.2/data
uv run --no-sync pytest -q -rs tests/test_release_051.py tests/test_policies.py tests/test_interfaces.py
```

Confirm that the D1 and D5 data tests ran. The D1 test freezes fold membership by original reference column, excluding 43 records with incomplete or conflicting source measurements. The local audit regenerated the split and compared the original out-of-fold recommendations. Public replay uses the frozen assignments and checks the full order. Recreating the source audit requires additional local records.

For D1, sort training IDs lexically, disclose the highest training prevalence assay (ties by assay ID), then rank remaining assays by descending score and ascending assay ID. For each compound in lexical ID order join its ID, disclosed assay and 191 ordered assay IDs with commas, append LF and hash the concatenated UTF-8 text. Expected SHA-256 is `f5d4a254a1077ea0a845b550ba043bd3659d4d136782bf5d5325bfe2004735f4`. Input checksums are in src/kinasescout/reference.py. The original split audit SHA-256 is `1de1ef0b4a1bce366e69193055af389bc3432eaaa5b43e4c29c1d503894356f5`.

The local service comparison used IDs 11959682, 16236469, 53239978 and 6539085 with illustrative AKT2 inhibition 91.13% plus the initialized toy. Service exclusions differ from D1 fold exclusions.

Local Windows checks used Python 3.13.18 and NumPy 2.5.5. All 18 new tests passed. The combined product and local research run passed 134 tests with three skips (two optional Torch tests and one symlink permission test). The read-only workbook audit emitted one openpyxl extension warning. Ruff lint and formatting passed. Research-only tests and private inputs are excluded from the public reproduction commands. For release checks, see the GitHub Actions run on the release commit.

## Distribution checks

The clean local wheel passed 120 product tests with four skips, including the local-only audit. The focused public reproduction command passed 39 tests. A separate NumPy-only installation ran the toy CLI with A3, A7, A4, A5, A6 in order.

[Candidate CI](https://github.com/dhkwnr97/KinaseScout/actions/runs/52052558168) passed on Ubuntu with Python 3.11 and Windows with Python 3.13. Each platform passed 121 product tests and skipped three (optional Torch and the local-only audit). The symlink test passed on both. The structural workflow had seven passes and two skips per platform. Both additional Bayesian tests passed on Windows. Counts overlap across environments and must not be added.

## Rollback

Keep original case files and run directories. Install the v0.5.0 wheel in a separate environment and inspect the inputs again. If rolling back, manually disable both primary splice assays and check catalog labels before ranking. No model weights, private cases or raw panels are distributed.
