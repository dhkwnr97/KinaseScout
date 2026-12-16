# Connect a local assistant

KinaseScout runs over standard input and output (stdio). It reads four named files per case and writes a new report for each run. The server makes no network requests. Your host may transmit tool responses to its model provider. Use de-identified case and source labels, and keep private data outside shared folders.

## Local marketplaces

Start with the [one-time build](../README.md#install-a-local-assistant-plugin). The generated directory contains a skill, a stdio configuration and both hosts’ manifests. It points to the installed Python environment and absolute input, output and reference paths. Rebuild in a new directory after moving any of them. Do not publish the generated folder. No credentials, raw cases, models or reference tables belong in it.

Use the local marketplace picker where supported. Alternatively run the commands for your host from the checkout.

**[Codex](https://developers.openai.com/plugins/build/plugins)**

```sh
codex plugin marketplace add ./dist/KinaseScout-local
codex plugin add kinasescout@kinasescout-local
```

**[Claude Code](https://code.claude.com/docs/en/plugin-marketplaces)**

```sh
claude plugin marketplace add ./dist/KinaseScout-local
claude plugin install kinasescout@kinasescout-local
```

Restart the session. If tools are missing, check the host’s enabled plugin list, the interpreter in `.mcp.json` and whether the host allows local stdio. Use the manual setup below as a fallback. Avoid registering the same server twice.

> KinaseScout으로 pkis-demo를 분석해 줘. 추천 검사 5개와 이웃 모델과의 차이, 제외 이유를 정리하고 HTML 보고서와 CSV 링크를 보여 줘.

For this public example without observations the expected order is KIT, ERBB4, PLK1, Aurora.C, PYK2. The results are suggestions. No measured outcome is implied.

## Phosphosite context

Run the following with an existing toy run ID and the synthetic CSVs in this checkout. Use a fresh destination.

```sh
kinasescout explain --run runs/RUN_ID --sites examples/synthetic/sites.csv --afk examples/synthetic/afk.csv --mapping examples/synthetic/kinases.csv --out runs/toy-sites
```

For the plugin place those three named CSVs in `cases/_annotations/DATASET_ID/` before starting a session. Use letters, digits, hyphens or underscores for the ID. Each file has a 20 MB server limit. The generated server enables `explain_sites(run_id, dataset_id)`. Manual servers require `--annotations`. Only registered data and a session run can be used. Do not supply arbitrary paths. The inference functions ignore these files.

Supply the uppercase substrate sequence in the `sequence` column and its SHA-256 in both tables. Missing sequence or a mismatch yields `ambiguous`. Positions start at one. Only S/T are supported. Preserve the source’s release or snapshot hash, HTTPS URL, scope (`top_k` or `complete`) and license. Leave missing rank or pair scores blank. The mapping file records a reviewed assay-to-kinase identity. Do not infer an isoform from a gene symbol. Unknown mapping is ambiguous. Absence from a partial list carries no negative label. Review the [AFK data terms](https://alphafold.ebi.ac.uk/download) before use. Keep noncommercial annotation data outside the distribution.

`explanation.json` and its own `report.html` preserve the ranking digest. The two scores refer to site confidence and kinase–site prediction. Neither quantifies drug inhibition. See [public data check](v0.3/RESULTS.md#alphafold-kinome).

## Install and check the executable

From the v0.4.0 source directory, install KinaseScout with the chemistry and MCP extras in a dedicated environment. These Windows PowerShell commands use the active Python 3.11+ installation.

```powershell
python -m venv .ks
.\.ks\Scripts\python.exe -m pip install ".[chem,mcp]"
.\.ks\Scripts\kinasescout.exe init --toy --input cases/demo
(Resolve-Path .\.ks\Scripts\kinasescout.exe).Path
```

On Linux or macOS use `.ks/bin/python` and `.ks/bin/kinasescout`. Keep the input root narrow and separate from the output root. Use a trusted directory that other accounts cannot modify.

## Configure a host

Replace the example absolute paths with your paths. The first example assumes you ran the commands above in `C:/Research`. Merge the following section into your [Codex configuration](https://developers.openai.com/codex/mcp/).

```toml
[mcp_servers.kinasescout]
command = "C:/Research/.ks/Scripts/kinasescout.exe"
args = ["mcp", "--toy", "--root", "C:/Research/cases", "--output-root", "C:/Research/runs"]
```

For [Claude Code](https://code.claude.com/docs/en/mcp), register a local server from the intended project directory.

```powershell
claude mcp add --transport stdio kinasescout -- C:/Research/.ks/Scripts/kinasescout.exe mcp --toy --root C:/Research/cases --output-root C:/Research/runs
```

For hosts that accept a JSON `mcpServers` configuration, use the same executable and arguments.

```json
{
  "mcpServers": {
    "kinasescout": {
      "command": "C:/Research/.ks/Scripts/kinasescout.exe",
      "args": ["mcp", "--toy", "--root", "C:/Research/cases", "--output-root", "C:/Research/runs"]
    }
  }
}
```

Restart the host after configuration. This project tests the SDK client and server together. Local marketplace installation was also checked with isolated CLI profiles. Desktop GUI installation and public distribution were not tested.

> Use KinaseScout on the demo folder. Compare the five selected assays with the structural neighbors, explain the exclusions and give me the report path.

The synthetic blend should return A3, A7, A4, A5 and A6. It excludes measured A1 and A2, primary target A9 and disabled A10. For real cases, prepare the [reference files](../README.md#use-the-pkis1-reference), replace `"--toy"` in the argument list with `"--reference", "C:/Research/reference"` and restart the host. Use cases initialized with that reference.

## Tool contract

| Call | Result |
| --- | --- |
| `inspect_input(relative_dir, policy=None)` | Policy-bound input ID, eligibility, counts, conditions and warnings |
| `run_analysis(input_id)` | New run ID, primary selection, evidence IDs and warnings |
| `compare_methods(run_id)` | Selected assays for every policy |
| `get_evidence(run_id, evidence_id)` | One disclosed observation summary, its source and units |
| `export_report(run_id)` | Paths relative to the output root and file hashes |

IDs are scoped to a server session. Files persist on disk. If an input changes, inspect it again. Use the CLI to diagnose an invalid case. No tool accepts a truth file. A [companion skill](../skills/kinasescout/SKILL.md) describes how to report results and uncertainty. Installing the skill alone does not start the server.

## One-request assay plan

For an explicitly requested continuous profile comparison, install `python -m pip install ".[bayes,chem,mcp]"` in the server environment and restart the host. Pass `policy="anchor_stack"` or `policy="twin"` at inspection. Use the returned ID for `run_analysis`. Inspect again to change policies. The default server continues to support cases without the bayes extra.

Read `requested_policy`, `effective_policy` and `fallback_reason`. The plan records baseline ranks, added and removed assays and a score breakdown. A signed term in `observation_terms` describes the fitted shift conditional on the other measurements. A positive term alone cannot establish a hit. See [profile methods and limits](v0.4/README.md).

Ask your assistant to “Analyze demo, compare the selected assays with the neighbor method, give me the order and stopping rule for finding one more hit, and link the local report.”

Read `assay_plan` from `run_analysis`. Use `maximum_tests` as a ceiling. If no assays qualify, the ordered list is empty and the stop threshold is null. For a nonempty list, `stop_at_inhibition_pct` applies to valid 1 µM measurements in sequential testing. Existing hits do not count. A simultaneous batch still requires all selected assays. Training counts refer to eligible references. Effective neighbors summarize the concentration of up to five positive similarity weights. Batch probability remains null.
