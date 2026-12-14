# Change log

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
