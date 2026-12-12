# KinaseScout

**Choose up to five unmeasured kinase assays for one compound.** KinaseScout combines chemical similarity and existing inhibition measurements, excludes unavailable and previously measured assays, and compares five ways to spend a fixed assay budget.

[Install the preview](https://github.com/dhkwnr97/KinaseScout/releases/tag/v0.1.0) · [Use a local assistant](docs/connector.md) · [Read the evidence](docs/methods.md)

This research preview supports compatible 1 µM enzyme activity assays from a 192-column PKIS1 reference. The default cutoff is 90% inhibition. A high score suggests a follow-up measurement. It cannot establish binding affinity, cellular effects, selectivity or clinical safety.

## Try it with fictional data

Use Python 3.11 or later in a virtual environment. The wheel runs on a CPU. The example needs no account, API key or reference download.

```sh
python -m pip install https://github.com/dhkwnr97/KinaseScout/releases/download/v0.1.0/kinasescout-0.1.0-py3-none-any.whl
kinasescout init --toy --input cases/demo
kinasescout inspect --toy --input cases/demo
kinasescout run --toy --input cases/demo --out runs
```

Open the `report.html` path printed by the last command. The example has six candidates. The default blend picks **A3, A7, A4, A5 and A6**, in that order. A1 and A2 were measured, A9 is the primary target and A10 is disabled. Run `init` only once per new folder.

To use a natural-language assistant, follow the [local MCP setup](docs/connector.md). The same analysis runs through the CLI and the connector.

## Use the PKIS1 reference

The explicit fetch command downloads three pinned files (2.43 MB in total) from [the informer dataset](https://github.com/SpencerEricksen/informers/tree/5fd3934f5789c371026fc9eece1846ff1294122b/data) and verifies their SHA-256 checksums. All other analysis runs locally. You can also point `--reference` to an existing copy of that data directory.

```sh
kinasescout fetch --dest reference
kinasescout init --reference reference --reference-id 6539592 --input cases/example
kinasescout inspect --reference reference --input cases/example
kinasescout run --reference reference --input cases/example --out runs
```

The example ID selects a reference structure. KinaseScout withholds the query and its structural group. The initial observation file contains only a header. Add your measurements before running to condition the recommendations on existing results.

For a new compound, install the optional chemistry dependency and create a fresh folder. The simple SMILES below illustrates the syntax only. Use a molecular structure appropriate to your project.

```sh
python -m pip install "kinasescout[chem] @ https://github.com/dhkwnr97/KinaseScout/releases/download/v0.1.0/kinasescout-0.1.0-py3-none-any.whl"
kinasescout init --reference reference --smiles "CC(=O)Nc1ccc(O)cc1" --input cases/new
kinasescout inspect --reference reference --input cases/new
```

SMILES analysis rebuilds all fingerprints with RDKit. Reference IDs use upstream distances. Results can differ. Review the [representation and applicability limits](docs/methods.md#structural-representation).

## Prepare a case

Use one compound per directory. Keep the generated headers, even when optional values are blank. Files use UTF-8, decimal points and a 2 MB limit per input.

| File | What to enter |
| --- | --- |
| `compounds.csv` | Use one local ID and either a reference ID or SMILES. If known, give the primary target ID and a supporting source together. |
| `panel.csv` | Retain the source assay IDs and construct labels. Mark unavailable tests `false`. Keep observed tests in the catalog. Set target IDs consistently so every assay for a declared primary target is excluded. |
| `observations.csv` | Enter one row per technical replicate. Use 1 µM and 0–100 percent inhibition. Leave unmeasured assays out. |
| `config.json` | Default batch budget is 5. Optionally set `min_similarity` between 0 and 1 to abstain below a chosen support threshold. |

The fictional case uses these rows.

```csv
compound_id,assay_id,concentration_uM,inhibition_pct,source_id,replicate_id
demo,A1,1,95,toy,1
demo,A2,1,10,toy,1
```

Use a single source ID for technical replicates within an assay and a distinct ID for each replicate. KinaseScout uses the median and flags values straddling 90%. Review out-of-range values at the source. Do not paste residual activity, fractional values, binding measurements or dose-response endpoints into the percent inhibition column. A number such as 0.95 means 0.95%. The software cannot verify the physical assay protocol from an ID.

## Read or evaluate a run

Each run creates a separate directory. The HTML report explains exclusions and policy overlap. `ranking.csv` contains the selected rows for each policy. Use the **blend** rows for the default batch. `run.json` includes the candidate set, observations, warnings, version information and hashes. `run.sha256` detects accidental changes to that manifest. Keep these files private.

To check a completed experiment, create a separate CSV with exactly `compound_id,assay_id,inhibition_pct,source_id`. Use one validated value per remaining candidate under the same assay conditions. Replace `RUN_ID` with the printed ID.

```sh
kinasescout evaluate --run runs/RUN_ID --truth heldout/truth.csv
```

A missing outcome remains unknown. The per-case conditional hit is defined only when all candidates have labels and at least one is positive. Evaluation verifies the saved files and prints JSON without changing the original run.

## Reproduce the benchmarks

```sh
kinasescout benchmark --reference reference
kinasescout benchmark --reference reference --scenario fixed
kinasescout benchmark --reference reference --scenario fixed-morgan
```

The last command requires the chemistry extra. In the historical replay, the blend reached 72.33% Hit@5 after disclosing a known positive for each of 77 multi-hit compounds at a 0.60 similarity split. With five assays chosen from training frequencies instead, the blend found an additional positive for **70 of 366** compounds. Those experiments answer different questions. See the [full denominators, uncertainty and sensitivity analysis](docs/methods.md). Independent validation remains open.

## Develop locally

```sh
uv sync --locked --all-extras
uv run --no-sync kinasescout fetch --dest data/raw/informers-1.0.2/data
uv run --no-sync pytest -q
uv run --no-sync ruff check src tests
uv build
```

Tests using the real panel skip when the pinned files are absent. The [MIT license](LICENSE) covers this software. Third-party data and dependencies retain their own terms. The release includes no third-party assay tables, model weights or patient data.
