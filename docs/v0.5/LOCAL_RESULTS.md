# KinaseScout v0.5 local development report

[Phase tracker](implementation/README.md) · [Test decisions](implementation/12_evidence.md) · [Registered scope](protocol.md) · [Research plan](RESEARCH_PLAN.md)

**Retain square_blend and withhold success probabilities.** This was an exploratory desktop run of previously inspected PKIS1 data. The strongest nonstructural model had a lower average Brier score, with an interval that included no improvement. No experimental structure met the exact assay identity requirement. The value of structural features remains unknown.

## What was reproduced

The reference checkout was the detached v0.4.0 tag, commit e3b2733a8571479501ad4090d3744b5249b6ef14. Tracked files in the checkout were read-only. The v0.5 development branch was separate. The only change to existing evaluation behavior is that an empty selection now returns an unknown event instead of a negative. Ranking is unchanged.

| D5 regression | All | Remaining positive possible | Default | Stack | Twin |
|---|---:|---:|---:|---:|---:|
| Fixed 0.60 components | 366 | 131 | 90 | 91 | 88 |
| Audited author series, supplied similarity | 323 | 113 | 43 | 38 | 39 |
| Audited author series, rebuilt Morgan | 323 | 113 | 41 | 37 | 36 |

The two independent selector captures matched on all ordered lists for 366 rows and three policies. SHA-256 was `b58b4a21aa47baaac0ab908b4d63430fcdc4298516936d114be6b74e052fedf9`. CLI and MCP over stdio agreed on 11959682, 16236469 and the synthetic example. The AKT2 observation of 91.13% inhibition was excluded from the recommendations. HTML receipt hashes vary with run ID. See [Phase 00](implementation/00_baseline.md).

## Simulated single-disclosure analysis

The estimand is the probability of at least one additional result at or above 90% inhibition at 1 µM among five new assays. D1 disclosed the training prevalence leader before using that compound's value. KIT was disclosed for 258 compounds and PLK1 for 65. This does not estimate the probability for an arbitrary single positive assay.

The analysis included 323 audited compounds. The remaining 43 lacked the required audited group assignment. Author series, shared parent connectivity and chiral Morgan radius-two similarities at least 0.60 formed 29 transitive groups. The largest had 43 members. The five held-out folds contained 65, 65, 65, 64 and 64 compounds. Four inner folds generated cross-fitted training events. Every outer fold was refitted with the undisclosed test responses inverted. No list or probability changed. The sealed Parquet file contains 969 unique compound and model pairs. The separate verification pass recomputed the losses and intervals from the file.

| D1 control | Brier | Log loss | Paired Brier difference vs B0 (95% interval) | Calibration intercept / slope |
|---|---:|---:|---|---|
| B0 smoothed training frequency | 0.14170 | 0.47494 | Reference | −3.763 / −1.011 |
| B1 constrained logistic using maximum and mean | 0.14153 | 0.47609 | −0.00017 (−0.00155 to 0.00129) | −3.701 / −0.954 |
| B2 Bayesian regression with a random series intercept | 0.13587 | 0.46621 | −0.00583 (−0.02339 to 0.00689) | −0.789 / 0.376 |

The models scored identical lists. Of 323 compounds, 52 had a new hit, 70 had a hit outside the list and 201 had no remaining positive. There were no abstentions, unknown outcomes or model fallbacks. The observed yield was 52/323 (16.1%). Conditional recovery was 52/122 (42.6%). Only 14 disclosed results were positive and these represented just two groups. Ten of these 14 had additional hits. This subgroup cannot support a reliable probability or calibration claim.

The interval uses 2,000 paired group resamples of fixed out-of-fold predictions, weighting observations by sampled cluster multiplicity. It omits uncertainty from refitting. Calibration diagnostics pool heterogeneous training folds. Decile counts are in comparison.json. The B2 calibration slope is far below one. The point estimate cleared the 0.005 improvement target, but the upper confidence bound exceeded zero. Independent evidence is absent.

B2 integrated new-series effects by 24-point Gauss–Hermite quadrature within each posterior draw. All five fits completed four sequential chains with 1,000 warmup and 1,000 retained draws per chain. There were zero divergences, maximum R-hat 1.00495, minimum bulk ESS 1,150.56 and minimum tail ESS 794.55. Four prior-generated datasets exercised simulation-based calibration. These are smoke checks. Four rank replicates cannot establish uniformity. Test files, splits and pinned environment are listed below.

## Experimental structure audit

The [source adapter](../../workflow/structures/README.md) checked all 192 assay labels. The primary unresolved reasons were construct uncertainty (176), multiple KLIFS matches (10), variants (4) and missing IDs (2). The independent review queue contains 44 unique assays, including a seeded sample of 30. No entries have two-person clearance. Three public compounds matched full InChIKeys. Only those three received a PubChem cross-check.

The targeted acquisition queried AKT1, AKT2 and AKT3. Of 112 KLIFS records, four independent experimental complexes were retained for quality control. All 340 aligned Cα positions were observed and 81 positions had at least one fingerprint bit. For four in-state AKT1/AKT2 pairs the median K1 was 0.87059 and median K2 was 0.58582 at each of 60, 70 and 80 required positions. Their distance scale used only this QC pool. K3 self-checks returned one. The four-position fixture returned 0.8 and 0.2. These scores describe similarity, not success probabilities.

No proxy was promoted to a verified assay construct. All 323 lists had zero approved structural matches. K3 lacked a positive anchor on 309 rows and verified mapping on the other 14. B3, K1–K3 model fits, shuffled controls and structural candidate selection remain open. The next useful input is source documentation of assay constructs, variants and panel identity, followed by independent adjudication of review_queue.csv. Training-only scales and state summaries must be recomputed after that gate. No structure inference or GPU expenditure can resolve missing experimental provenance.

## Reproduction

Run from the repository root. Local evidence is under ignored `runs/v0.5/`. Reference and audit data are not distributed. Use [the input audit](../v0.3/RESULTS.md) to reconstruct a missing audit. The baseline setup used Python 3.13.18, one BLAS thread, a detached checkout, and copies of the three verified inputs plus the three raw audit files. Choose fresh output directories for repeat runs.

~~~powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$root = (Get-Location).Path
$ref = "$root/data/raw/informers-1.0.2/data"
$audit = "$root/tmp/rc-audit"
$b = "$root/runs/v0.5/00/repeat"
New-Item -ItemType Directory $b
Copy-Item docs/v0.5/protocol.md $b
git worktree add --detach "$b/source" v0.4.0
Push-Location "$b/source"
uv sync --locked --all-extras --group audit --python 3.13
uv run --no-sync python docs/v0.4/reproduce.py --reference $ref --audit $audit --out "$b/baseline-fixed040.json"
uv run --no-sync python "$root/docs/v0.5/baseline.py" --reference $ref --audit $audit --run $b
Pop-Location
uv run --locked --all-extras --group audit python -m pytest -q -rs tests workflow/structures
uv run --no-sync ruff check src tests workflow infra docs/v0.5
~~~

For the synthetic workflow use [the WSL2 instructions](../../workflow/README.md). For the live synthetic storage and queue trials see [the service notes](../../infra/README.md). For real structural QC, keep the immutable AKT snapshot and the verified audit inputs. In WSL2 with the Phase 01 environment active, use the Windows project environment with chem, audit and bayes installed. The following command uses a fresh work directory.

~~~bash
root="$PWD"
mkdir runs/v0.5/02/qc-repeat
cd runs/v0.5/02/qc-repeat
snakemake --snakefile "$root/workflow/structures/Snakefile" --cores 1
~~~

This replay writes a QC-only manifest, never a user release. All 13 outputs agreed byte-for-byte with the direct adapter and scoring run. Immediate replay ran no jobs. Use the isolated Windows CPU environment below for inference. The original process was pinned to a single logical CPU. The dependencies are research-only.

~~~powershell
$env:PYTHONPATH = "$root/src"
$env:JAX_PLATFORMS = 'cpu'
$env:JAX_ENABLE_X64 = 'True'
$env:XLA_FLAGS = '--xla_cpu_multi_thread_eigen=false'
$f = "$root/runs/v0.5/04/repeat"
New-Item -ItemType Directory $f
Copy-Item docs/v0.5/protocol.md $f
uv venv .venv-study-repeat --python 3.13
$py = "$root/.venv-study-repeat/Scripts/python.exe"
uv pip sync --python $py docs/v0.5/study-windows-py313.txt
& $py -m pytest -q docs/v0.5
& $py docs/v0.5/inference.py $f
& $py docs/v0.5/study.py --reference $ref --audit $audit --run $f
& $py docs/v0.5/validation.py $f runs/v0.5/02/akt-pilot $ref "$f/verified"
~~~

The study command is specific to the complete audited PKIS1 subset. Unsupported budgets or missing training support stop the analysis. The validation command is restricted to the current empty structure allowlist. Replacing the QC inputs with eligible structures requires a new registered analysis. Neither command is a deployment path. No candidate was frozen for external validation. No version was released.

## [Construct review and exploratory control](CONSTRUCT_AUDIT.md)

- [x] 02-T1 source audit completed for 44/44 assays. All have supplier, product, lot and matching accession.
- [ ] 02-T1 independent review pending for 44/44. No historical construct verified.
- [x] 04-T4 exploratory family control reproduced twice on 323 lists. No demonstrated gain over B2. See runs/v0.5/04/family-0740-repeat/vs_B2.json.
- [ ] 04-T4 structural contrasts and 04-T5 candidate selection remain blocked.
