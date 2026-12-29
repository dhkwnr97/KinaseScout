# KinaseScout

## KinaseScout v0.6.1 Research Preview

[AKT1 evidence update](docs/v0.6.1/RELEASE.md) documents the PKIS1 lot match and the differences from PDB 3MVH. This annotation does not change rankings or transfer to unrelated panels.

Download **KinaseScout-ChatGPT-0.6.1.zip** or **KinaseScout-Claude-0.6.1.zip** from Assets. In your desktop app choose Plugins → Add → Upload plugin, select the matching ZIP and enable it. Use a session that can execute Python 3.11+ with NumPy and RDKit. The skill runs locally in the host execution environment without a separate MCP server. A chat-only session cannot run the engine.

Try “Use KinaseScout to compare gefitinib on PKIS2 and KiRHub. Three assays each.” For confidential structures, attach a one-row SMILES CSV or a single SDF instead of using a public lookup. Check the host's privacy settings before sharing compounds.

The original PKIS1 default is preserved. Explicit comparisons use eight independent single-dose panels, including a conservative PKIS1 subset. The budget applies per panel. Exact-structure KCGS and Kinobeads annotations do not affect rank. Custom Mode A supports complete single-condition bundles. Scores are exploratory priorities, not probabilities. No prospective improvement is claimed.

[Reference data and attribution](https://doi.org/10.5281/zenodo.25735105) · [Software](https://github.com/dhkwnr97/KinaseScout). Source-specific terms apply to bundled data. The MIT license covers software only.

Both extracted plugin runners were tested with the PKIS1 demo and a two-panel structure query. Host GUI acceptance remains unverified.

[Download desktop plugins](https://github.com/dhkwnr97/KinaseScout/releases/tag/v0.6.1) · [Panel processing, formulas and exclusions](docs/v0.6.0/SOURCES.md)

```mermaid
flowchart TD
 A[Compound or uploaded structure] --> B[Verify identity]
 B --> C[Choose assay panels]
 C --> D[Remove matching connectivity]
 D --> E[Rank assays within each protocol]
 B --> F[Look up exact structure annotations]
 E --> G[Compare labels and report limitations]
 F --> G
 G --> H[HTML and CSV]
```

For local custom data run `python -m kinasescout.custom_panel example lab`, replace the example matrix and protocol, then run `python -m kinasescout.custom_panel pack lab bundle`. Use `python -m kinasescout.panel_report bundle --smiles CCO --budget 3 --out results`. Supply a fresh output directory. The template is fictional.

## Original PKIS1 workflow

**Choose up to five unmeasured kinase assays for one compound.** KinaseScout combines chemical similarity and existing inhibition measurements, excludes unavailable and previously measured assays, and compares multiple ways to spend a fixed assay budget.

[v0.4 results and limitations](docs/v0.4/README.md) · [v0.3.1 evidence](docs/v0.3.1/BAYES_RESULTS.md) · [Change log](CHANGELOG.md) · [Use a local assistant](docs/connector.md) · [Read the evidence](docs/methods.md)

This research preview supports compatible 1 µM enzyme activity assays from a 192-column PKIS1 reference. The default cutoff is 90% inhibition. A high score suggests a follow-up measurement. It cannot establish binding affinity, cellular effects, selectivity or clinical safety.

[Releases](https://github.com/dhkwnr97/KinaseScout/releases) · [Install](#install) · [Assistant](#install-a-local-assistant-plugin) · [Toy walkthrough](#try-it-with-fictional-data) · [Your data](#prepare-a-case) · [Scoring](#how-the-ranking-works) · [Benchmarks](#reproduce-the-benchmarks)

## Which experiment should I run next?

Suppose a lead inhibits its intended kinase and you can afford five more enzyme assays. Related compounds may inhibit a second kinase. A positive result on your lead may also point to a recurring pattern across the panel. KinaseScout combines these clues to prioritize experiments.

| Question | What to inspect | What to verify experimentally |
|---|---|---|
| Which potential off-targets deserve attention? | Default shortlist and structural neighbors | Activity on the relevant construct under comparable conditions |
| Does my measured profile change the shortlist? | Compare neighbor, co-hit and blended rankings | Reproducibility of the shared inhibition pattern |
| Could a kinase be relevant to a phosphosite? | Optional kinase–substrate annotations | Cellular exposure, target engagement and site-specific changes |

In computer-aided drug design (CADD), use the shortlist during lead profiling. Record your assay budget, save the ranking and evaluate it against new measurements. The objective rewards **at least one additional hit**. A low rank cannot clear a safety liability. Keep mandatory safety assays in your experimental plan. Single-dose inhibition alone gives neither an IC50 nor a binding mechanism.

## Install

Use Python 3.11+ and a CPU. Extract the release's **Source code (zip)** and open its directory or clone the tag below.

```sh
git clone --branch v0.6.1 --depth 1 https://github.com/dhkwnr97/KinaseScout.git
cd KinaseScout
python -m venv .ks
```

If you downloaded the ZIP, run only the last command. Activate with `.\.ks\Scripts\Activate.ps1` in PowerShell or `source .ks/bin/activate` in Bash. If activation is restricted, use [explicit executable paths](docs/connector.md#install-and-check-the-executable).

```sh
python -m pip install ".[chem,mcp]"
kinasescout --version
```

For the toy and reference-ID CLI alone, `python -m pip install .` suffices. The `chem` extra adds RDKit for SMILES. The `mcp` extra supports the Model Context Protocol. The `bayes` extra adds SciPy for profile comparisons and Bayesian replays. To install all three from the downloaded release, use `python -m pip install "kinasescout-0.6.1-py3-none-any.whl[bayes,chem,mcp]"`.

## What changed in v0.5.3 Research Preview

Audit the effect of chemical grouping, first-assay choice and positive-only disclosure using the three pinned public inputs. The default recommender stays on `square_blend`. The new benchmarks are offline development diagnostics. See [results and limitations](docs/v0.5.3/RELEASE.md) and the [analysis plan](docs/v0.5.3/PLAN.md).

```sh
kinasescout fetch --dest reference
kinasescout benchmark --reference reference --scenario robustness
kinasescout benchmark --reference reference --scenario robustness-morgan
```

The second benchmark requires the chem extra. Each JSON report gives hit counts at 1, 3 and 5, all-case and conditional rates, recovered pairs, sequential and batch costs, paired disclosure controls and service-like simulations. Report the scenario and denominator with each result. The PKIS1 grouped benchmark and a service query have different training exclusions.

## What changed in v0.5.2 Research Preview

Use the HTML report or inspect `assay_plan.assay_context` and `assay_plan.neighbors` in run.json to check PKIS1 conditions, training neighbors and their measured inhibition. The scoring rule is unchanged. The panel metadata applies to the original screen. Verify your own reagent before comparing results. The [validation report](docs/v0.5.2/RELEASE.md) covers all 192 assays and sensitivity to chemical representation and splitting.

With the chem extra, use `from kinasescout.chemistry import audit_structure` and call `audit_structure(smiles)` locally to inspect retained and removed components, full and parent InChIKeys, unspecified tetrahedral centers and RDKit version. The result includes the input structure. Keep it private when appropriate. The default report does not export the query SMILES.

## What changed in v0.5.1 Research Preview

Reinspect existing inputs. We now reject inconsistent assay and target IDs and exclude both splice assays of a declared LYN or PRKCB primary. CLI, MCP and HTML share the input ID. The PKIS1 scoring rule is unchanged. See [validation and migration](docs/v0.5.1/RELEASE.md) for the public D1 replay and its limits.

## What changed in v0.5.0 Research Preview

The default ordering and optional v0.4 policies remain available. Check the new `release_decision` in inspection and run results. For example, `{"status":"HOLD","reason":"No independent cohort or approved structures","atlas_id":null,"probability":null}` means the ranking is available when supported but no success rate is approved. The HTML report and `assay_plan.construct_evidence` describe reviewed picks. An absent entry means the assay was outside the review or the reference did not match. Grade letters describe construct evidence, never the likelihood of a hit.

[Release comparison and limitations](docs/v0.5/RELEASE.md) · [Pocket experiment](docs/v0.5/POCKET_RESULTS.md) · [Evidence grades](docs/v0.5/construct_grades.csv)

## What changed in v0.4

**Why did this assay rank highly?** The report and `assay_plan.breakdown` now separate chemical evidence from co-activity. For a profile comparison they also show the baseline rank and which assays entered or left the plan. The default ranking and CSV were unchanged in all 366 PKIS1 comparisons with the released 0.3.1 wheel.

Two experimental policies use the magnitude of inhibition, including values below 90%. Use `anchor_stack` for signed contributions from each disclosed assay or `twin` for a comparison with compounds that have similar measured profiles. Neither consistently improved results. Keep the default for routine runs. With an existing [PKIS1 case](#prepare-a-case) containing measurements, run from the checkout.

```sh
python -m pip install ".[bayes]"
kinasescout inspect --reference reference --input cases/pkis-demo --policy anchor_stack
kinasescout run --reference reference --input cases/pkis-demo --policy anchor_stack --out runs
kinasescout run --reference reference --input cases/pkis-demo --policy twin --out runs
kinasescout benchmark --reference reference --scenario bayes
```

The benchmark command needs only the downloaded reference. It reports paired wins and losses, 95% Bayesian intervals and the risk of a loss exceeding two percentage points. In the fixed replay the default found 90 additional hits in 366 cases, versus 91 for the stack and 88 for the profile comparison. In the audited chemical-series replay the counts were 43, 38 and 39 in 323 cases. [Methods, panel results and reproduction](docs/v0.4/README.md) explain why success probabilities remain unavailable. Without measurements, both options fall back to the default.

## Install a local assistant plugin

Build a local marketplace once per computer. Keep the environment installed. The example uses a public reference ID and no initial measurements.

```sh
python -m pip install ".[chem,mcp]"
kinasescout fetch --dest reference
kinasescout init --reference reference --reference-id 16236469 --input cases/pkis-demo
kinasescout plugin --root cases --output-root runs --reference reference --out dist/KinaseScout-local
```

Add the absolute path to **dist/KinaseScout-local** as a local marketplace in Codex or Claude Code. Install **kinasescout** from **kinasescout-local** and start a fresh session. See [host commands and troubleshooting](docs/connector.md). Private inputs stay outside the plugin directory. Your assistant host may send tool results to its provider.

> Use KinaseScout on pkis-demo. Show the top five assays, compare them with the neighbor policy, explain exclusions and link the HTML report and CSV.

| Host | Add marketplace | Install |
|---|---|---|
| Codex | `codex plugin marketplace add ./dist/KinaseScout-local` | `codex plugin add kinasescout@kinasescout-local` |
| Claude Code | `claude plugin marketplace add ./dist/KinaseScout-local` | `claude plugin install kinasescout@kinasescout-local` |

> KinaseScout으로 pkis-demo를 분석해 줘. 추천 검사 5개와 제외 이유를 설명하고, 이웃 모델과 비교해서 HTML 보고서와 CSV 링크를 보여 줘.

Expect KIT, ERBB4, PLK1, Aurora.C and PYK2 for the unedited public case. The plugin can inspect a case, rank assays, compare policies, retrieve observation evidence, export reports and explain registered sites. Keep held-out outcomes outside the assistant input directory.

For your own data, [prepare one case per compound](#prepare-a-case) under the configured input root. A local assistant with file access can help translate existing tables. Verify assay IDs, concentrations, units and replicates before ranking. Never infer missing measurements. For a fully offline first run, replace the reference arguments with `--toy` and use the [fictional case](#try-it-with-fictional-data).

## What changed in v0.3

The study withholds an entire author-defined chemical series at a time. After five observed assays, success means at least one further hit among the next five. There were 113 compounds with any remaining hit. All 323 compounds count toward yield.

| Policy | Supplied ECFP4 | Rebuilt Morgan |
|---|---:|---:|
| **square_blend** | **43/323** | **41/323** |
| Empirical residuals, all targets | 45/323 | 43/323 |
| Exploratory canonical pocket | 46/323 | 43/323 |
| Matched family control | 46/323 | 44/323 |
| Greedy scenario coverage | 34/323 | 35/323 |

No challenger qualified. The pocket comparison used provisional accession-level features. The original study could not complete the prespecified construct-level and neural comparisons. A [follow-up exploratory neural study](docs/v0.3/neural/README.md) trained a D-MPNN and evaluated frozen ESM-2 on public data. Neither qualified. Defaults stay **square_blend** for continuous PKIS1 and **blend** for binary panels. [Study results, negative controls and reproduction](docs/v0.3/RESULTS.md) explain why. Optional [phosphosite explanations](docs/connector.md#phosphosite-context) run separately after ranking.

## Try it with fictional data

Run from the v0.5.3 source directory. Use Python 3.11 or later in a virtual environment. The wheel runs on a CPU. The example needs no account, API key or reference download.

```sh
python -m pip install .
kinasescout init --toy --input cases/demo
kinasescout inspect --toy --input cases/demo
kinasescout run --toy --input cases/demo --out runs
```

Open the `report.html` path printed by the last command. The example has six candidates. The default blend picks **A3, A7, A4, A5 and A6**, in that order. A1 and A2 were measured, A9 is the primary target and A10 is disabled. Run `init` only once per new folder.

Read the ordered plan in the report or in the JSON field `assay_plan`. If you only need one additional hit and can wait for each valid result, stop at the first measurement of at least 90% inhibition at 1 µM. Run all selected assays for a full batch profile. A short or empty list respects the original eligibility checks. Training hits and effective neighbor count describe reference support. They cannot quantify the chance of success.

To use a natural-language assistant, follow the [local MCP setup](docs/connector.md). The same analysis runs through the CLI and the connector.

### Compare, explain and evaluate

In `ranking.csv`, compare `blend` with `coverage`. Coverage selects A8 instead of A6 because it rewards newly covered reference profiles. A1 at 95% contributes to co-hit. A2 at 10% is excluded from further selection and adds no positive evidence.

Replace `RUN_ID` below with the returned `run_id`. In PowerShell you can also repeat the run with an input check and capture the ID automatically.

```powershell
$case = kinasescout inspect --toy --input cases/demo | ConvertFrom-Json
$result = kinasescout run --toy --input cases/demo --out runs --expected-id $case.input_id | ConvertFrom-Json
Start-Process $result.report
$result.run_id
```

```sh
kinasescout explain --run runs/RUN_ID --sites examples/synthetic/sites.csv --afk examples/synthetic/afk.csv --mapping examples/synthetic/kinases.csv --out runs/toy-sites
kinasescout evaluate --run runs/RUN_ID --truth examples/synthetic/truth.csv
```

1. Open `runs/toy-sites/report.html`. Missing mappings remain ambiguous. The explanation records the ranking hash so you can check that the order stayed unchanged.
2. Look for `complete: true` and `measured: 6`. The fictional outcomes include A3 at exactly 90% and A8 at 95%. The blend finds A3, so `conditional_hit` is true. This example checks the workflow only.
3. For a local assistant trial, run `kinasescout plugin --toy --root cases --output-root runs --out dist/KinaseScout-toy`. Register that directory with [one host](docs/connector.md#local-marketplaces) and ask about `demo`. Use a separate profile or remove the toy registration before installing the real reference. For manual stdio integration, use `kinasescout mcp --toy --root cases --output-root runs --annotations` as the host command. It waits for protocol messages.

## Use the PKIS1 reference

The explicit fetch command downloads three pinned files (2.43 MB in total) from [the informer dataset](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data) and verifies their SHA-256 checksums. Inference runs locally. The separate research command `prepare-targets` can query public IDs only when explicitly enabled. You can also point `--reference` to an existing copy of that data directory.

```sh
kinasescout fetch --dest reference
kinasescout init --reference reference --reference-id 6539592 --input cases/example
kinasescout inspect --reference reference --input cases/example
kinasescout run --reference reference --input cases/example --out runs
```

The example ID selects a reference structure. KinaseScout withholds the query and its structural group. The initial observation file contains only a header. Add your measurements before running to condition the recommendations on existing results.

For a new compound, install the optional chemistry dependency and create a fresh folder. The simple SMILES below illustrates the syntax only. Use a molecular structure appropriate to your project.

```sh
python -m pip install ".[chem]"
kinasescout init --reference reference --smiles "CC(=O)Nc1ccc(O)cc1" --input cases/new
kinasescout inspect --reference reference --input cases/new
```

SMILES analysis rebuilds all fingerprints with RDKit. Reference IDs use upstream distances. Results can differ. Review the [representation and applicability limits](docs/methods.md#structural-representation).

## Prepare a case

Use one compound per directory. Keep the generated headers, even when optional values are blank. Files use UTF-8, decimal points and a 2 MB limit per input.

| File | What to enter |
| --- | --- |
| `compounds.csv` | Use one local ID and either a reference ID or SMILES. If known, give the primary target ID and a supporting source together. |
| `panel.csv` | Retain the source assay IDs and construct labels. Mark unavailable tests `false`. Keep observed tests in the catalog. Keep the generated target ID equal to its assay ID. LYN splice assays also accept LYN or P07948, and PKC.beta1/2 also accept PRKCB or P05771. A declared primary excludes both assays in its pair. Other aliases are unsupported. |
| `observations.csv` | Enter one row per technical replicate. Use 1 µM and 0–100 percent inhibition. Leave unmeasured assays out. |
| `config.json` | Budget accepts integers 1–192. The default and Hit@5 evaluation budget is 5. Other budgets trigger a warning. Optionally set `min_similarity` between 0 and 1 to abstain below a chosen support threshold. |

The fictional case uses these rows.

```csv
compound_id,assay_id,concentration_uM,inhibition_pct,source_id,replicate_id
demo,A1,1,95,toy,1
demo,A2,1,10,toy,1
```

Use a single source ID for technical replicates within an assay and a distinct ID for each replicate. KinaseScout uses the median and flags values straddling 90%. Review out-of-range values at the source. Do not paste residual activity, fractional values, binding measurements or dose-response endpoints into the percent inhibition column. A number such as 0.95 means 0.95%. The software cannot verify the physical assay protocol from an ID.

## Read or evaluate a run

Each run creates a separate directory. The HTML report explains exclusions and policy overlap. `ranking.csv` contains the selected rows for each policy. Use the policy named by `default_policy` in run.json. PKIS1 uses **square_blend**, while the binary toy retains **blend**. `run.json` includes the candidate set, observations, warnings, version information and hashes. `run.sha256` detects accidental changes to that manifest. Keep these files private.

To check a completed experiment, create a separate CSV with exactly `compound_id,assay_id,inhibition_pct,source_id`. Use one validated value per remaining candidate under the same assay conditions. Replace `RUN_ID` with the printed ID.

```sh
kinasescout evaluate --run runs/RUN_ID --truth heldout/truth.csv
```

A missing outcome remains unknown. The per-case conditional hit is defined only when all candidates have labels and at least one is positive. Evaluation verifies the saved files and prints JSON without changing the original run.

## How the ranking works

**1. Define the comparison.** Operational PKIS1 runs exclude the query and its connected similarity group at the 0.60 threshold, including compounds linked through intermediate neighbors. Only the remaining reference rows contribute to the estimates below. Filter measured, disabled and declared primary-target assays out of the decision set.

**2. Estimate chemical support.** Let $x_{ij}$ be the reference inhibition fraction for compound $i$ and assay $j$, and $h_{ij}=\mathbf{1}[x_{ij}\geq 0.90]$. Take up to five nearest reference compounds with positive Tanimoto similarity $s_i$. Compute

$$
Q_j=\frac{\sum_{i\in N}s_i x_{ij}^2}{\sum_{i\in N}s_i}.
$$

Squaring gives stronger responses more influence while preserving differences below the cutoff. For example, 80% and 40% contribute 0.64 and 0.16 before weighting. For binary data, substitute $h_{ij}$ for $x_{ij}^2$.

**3. Use disclosed hits.** Let $p_j$ be the training hit frequency, $n_a$ the number of training compounds hitting assay $a$, and $n_{aj}$ the number hitting both. For the set $P$ of observed query hits, use

$$
C_j=\frac{1}{|P|}\sum_{a\in P}\frac{n_{aj}+p_j}{n_a+1}.
$$

One extra observation at the background rate stabilizes rare pairs. If $P$ is empty, use $C_j=p_j$. A measured negative removes an assay from consideration without adding a co-hit term.

**4. Spend the budget.** Rank eligible assays by $S_j=(Q_j+C_j)/2$ and take up to the budget. Equal weights are a design choice. These scores have no calibrated probability interpretation. If the run abstains, review the structure and reference support.

**5. Check outcomes separately.** A case succeeds when any selected assay reaches the cutoff. Overall yield divides successes by all cases. Conditional Hit@5 divides by cases where at least one remaining assay could succeed. Reporting both separates the opportunity to find a hit from the ability to rank it.

## Reproduce the benchmarks

```sh
kinasescout benchmark --reference reference
kinasescout benchmark --reference reference --scenario fixed
kinasescout benchmark --reference reference --scenario fixed-morgan
```

The last command requires the chemistry extra. In the historical replay, the blend reached 72.33% Hit@5 after disclosing a known positive for each of 77 multi-hit compounds at a 0.60 similarity split. With five assays chosen from training frequencies instead, the blend found an additional positive for **70 of 366** compounds. Under the same fixed-panel protocol, **square_blend found 90 of 366** (68.70% of 131 eligible compounds). The historical replay answers a different question. See the [full denominators, uncertainty and sensitivity analysis](docs/methods.md). Independent validation remains open.

For sensitivity checks use `--scenario fixed-strict` (0.50 similarity threshold) or `--scenario fixed-union` (combined exclusions). The toy has no real chemical series. Follow the [research commands](docs/v0.3/RESULTS.md) for `audit-inputs`, `prepare-targets` and `study`, and the [separate neural workflow](docs/v0.3/neural/README.md). These require additional datasets. Ranking a case requires no training step.

## Develop locally

```sh
uv sync --locked --all-extras
uv run --no-sync kinasescout fetch --dest data/raw/informers-1.0.2/data
uv run --no-sync pytest -q
uv run --no-sync ruff check src tests
uv build
```

Tests using the real panel skip when the pinned files are absent. The [MIT license](LICENSE) covers this software. Third-party data and dependencies retain their own terms. The release includes no third-party assay tables, model weights or patient data.
