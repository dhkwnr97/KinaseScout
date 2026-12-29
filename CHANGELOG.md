# Change log

## 0.6.1 Research Preview

- Match the PKIS1 AKT1 assay to a historical lot and distinguish its full-length sequence from PDB 3MVH chain A. The public summary excludes the certificate file.
- Restrict this annotation to the original reference and its verified comparison subset. Ranking, probability holds and the eight panel datasets are unchanged.
- [Evidence and limitations](docs/v0.6.1/RELEASE.md).

## 0.6.0 Research Preview

- Add two portable desktop archives, independent panel comparisons, a custom panel importer and structure-linked annotations. See [release notes](docs/v0.6.0/RELEASE.md).

## 0.5.3 Research Preview

- Add reproducible grouped benchmarks for supplied and chiral Morgan similarities. Separate first-assay choice from changes in the training groups.
- Report whole-component uncertainty, paired wins, losses, positive-pair retention and experimental cost. Keep the research selector offline and probabilities withheld.
- [Validation report](docs/v0.5.3/RELEASE.md) and [analysis plan](docs/v0.5.3/PLAN.md).

## 0.5.2 Research Preview

- Show PKIS1 assay provenance, reported conditions and the closest reference compounds behind each baseline recommendation. All condition and construct annotations stay outside ranking.
- Add a local structure audit. Recognize the explicitly specified tartaric acid spectator from two source salts. Keep stereoisomers separate and reject unrecognized mixtures.
- Recheck 366 structures, 192 assays and all 323 D1 rankings. [Evidence, limitations and reproducibility](docs/v0.5.2/RELEASE.md).

## 0.5.1 Research Preview

- Check assay and target identity before ranking. Exclude both LYN or both PRKCB splice assays for a declared primary. Reinspect custom catalogs after upgrading.
- Show the input ID in HTML and MCP and flag budgets outside the five-assay benchmark.
- Add a public regression test covering 323 full D1 rankings. Verify the built wheel against its project version. [Results and migration](docs/v0.5.1/RELEASE.md).

## 0.5.0 Research Preview

- Retain v0.4.0 rankings, cutoffs, opt-in policies and null success probabilities. Explain withheld estimates in CLI, MCP and HTML.
- Include descriptive evidence for reviewed PKIS1 recommendations. The 44-assay review found no independently verified historical lot. No external structural download is required.
- Fix retrospective evaluation of an empty recommendation. Its hit status is unknown (`null`) instead of a failure.
- Document grouped D1 probability experiments, a negative incremental pocket result and the limits of the synthetic Atlas tests. [Release evidence](docs/v0.5/RELEASE.md).

## 0.4.0

- Explain scores, baseline ranks and changes in the ordered assay plan through HTML, JSON and MCP.
- Add two opt-in profile policies, `anchor_stack` and `twin`, in the optional `bayes` extra. Retain the existing default and report explicit fallbacks.
- Add `benchmark --scenario bayes` with paired group uncertainty, a research-only calibration diagnostic and a [cross-panel analysis](docs/v0.4/README.md). Gains varied by panel and holdout design.
- Keep the base install NumPy-only. Existing case files, default IDs and ranked CSVs remain compatible.

## 0.3.1

- Show training hit counts, policy overlap and effective chemical neighbor count in the local report.
- Return an ordered assay plan through CLI and MCP. Keep simultaneous testing available and explain when a sequential first-hit stop applies.
- Preserve existing rankings and abstention. Withhold probability estimates after grouped development checks.
- Add optional SciPy and scikit-learn research dependencies. The base installation still requires only NumPy.

## 0.3.0

- Add a local marketplace builder for Codex and Claude Code. Keep the five existing MCP tools and opt into registered annotation datasets with `--annotations`.
- Add `audit-inputs`, `prepare-targets`, `study` and `explain`. Separate training, public ID retrieval, held-out evaluation and post-ranking context.
- Reconstruct 323 complete PKIS1 cases, replay 62 series comparisons and verify the four 366-compound regressions. Record paired outcomes, family permutations, cluster intervals and release decisions.
- Keep the continuous and binary defaults. No candidate bundle is approved. See [development results](docs/v0.3/RESULTS.md).
- Keep existing case files and default snapshot IDs. Explicit requests bind the policy and any approved bundle to the ID. Pass `--expected-id` to guard a CLI run against edits since inspection.

## 0.2.0

See the [original release evidence](docs/v0.2/README.md).
