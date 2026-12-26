# KinaseScout 0.5.0 Research Preview

## What users get

| Behavior | 0.4.0 | 0.5.0 |
|---|---|---|
| PKIS1 default and opt-in policies | square_blend, anchor_stack, twin | Same policies, ranking and 90% cutoff |
| Success probability | null | null with an explicit HOLD decision and reason |
| Follow-up evidence | Score breakdown and observations | Also shows reviewed construct grades and example PDB chains when available |
| Empty recommendation evaluated against follow-up data | Counted as a miss | Unknown, consistent with no observable event |
| Structural calculations during ranking | None | None |

Use the [toy walkthrough](../../README.md#try-it-with-fictional-data). The toy has no real construct annotations. With the pinned PKIS1 reference, initialize a case with reference ID 11959682 and no measurements. The D0 demonstration includes AKT1, grade C. Inspect `assay_plan.construct_evidence.AKT1` in run.json. The PDB example identifies a public pocket match, not a verified assay reagent. A grade is never a score. CLI and MCP clients should tolerate the new fields. Reinspect cases after upgrading.

## What failed and what is withheld

- [Phase 02](CONSTRUCT_AUDIT.md) reviewed 44 assays. No exact historical construct was independently verified. AKT2 had consistent certificates but the study omitted the suffix. AKT1 lacked a historical certificate. Grades A/B/C/D were 0/1/17/26.
- [Phase 04](POCKET_RESULTS.md) evaluated the same five recommendations on 323 D1 cases in 29 series. There were 52 additional-hit events. These are retrospective list outcomes, not prospective success probabilities or an improvement over the v0.4 ranking benchmark.
- The pocket model reduced Brier loss from 0.141703 (constant) to 0.133185. The paired 95% interval for the difference crossed zero. Adding identity to the availability control worsened Brier by 0.001027 [0.000257, 0.002081]. Geometry and contact models lacked eligible support. No model was promoted.
- [Phase 09](approval_matrix.json) has zero independent approvals. No scientific release of calibrated probabilities, budget curves, structural scoring or ranking changes. A measured inhibition percentage cannot substitute for a probability.

## Installation and rollback

Use the release wheel with Python 3.11 or later. Verify the SHA-256 digest against the release checksum file before installing. The base wheel needs NumPy only. The source tree contains research scripts and implementation notes. Private certificates, raw structures, local cases, trained models and cloud credentials are excluded. The [source audit](CONSTRUCT_AUDIT.md) describes restricted local inputs. The package does not redistribute the underlying databases. Consult the original providers for reuse terms.

To roll back, install the verified [0.4.0 wheel](https://github.com/dhkwnr97/KinaseScout/releases/tag/v0.4.0) into a separate environment with the same extras, point the connector at that executable and inspect the original inputs again. Preserve previous outputs. Empty-set evaluation differs between versions.

## Tested scope

Local run 11/preview used isolated Python 3.13 environments for both wheels, NumPy 2.5.5 and [offline.py](offline.py). Public compound 11959682 gave identical ordered recommendations for D0, illustrative D1 and D5. After five warmups each, the 0.5.0 p95 times were 34.45, 35.18 and 35.15 ms across 100 calls per case. No Python socket events occurred. These are single-machine measurements, excluding installation and host generation. The MCP stdio test does not certify Codex or Claude Code host privacy or behavior.

No production structural Atlas, new external cohort, physical multi-node benchmark, paid GPU run or Zenodo DOI is part of this preview. See the [evidence index](implementation/12_evidence.md).
