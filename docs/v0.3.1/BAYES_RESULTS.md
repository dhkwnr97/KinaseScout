# Bayesian evidence and assay decisions in 0.3.1

**Release decision.** Retain square_blend for continuous panels and blend for binary panels. Publish support counts and a first-hit stopping option. Withhold both marginal and batch probabilities. All comparisons below are retrospective development analyses.

[Plan](BAYES_PLAN.md) · [Aggregate metrics](bayes_metrics.txt) · [Predictive checks](bayes_predictive.txt) · [Exploratory shrinkage](bayes_shrink.txt)

## P0–P1. Population and leakage controls

Can a hierarchical model improve the chance of finding at least one additional hit? For each held-out chemical series in [PKIS1](https://pubmed.ncbi.nlm.nih.gov/26501955/), reveal five training-prevalence leaders. A hit requires at least 90% inhibition at 1 µM. Select five from the remaining 187 assays. Of 323 audited compounds in 31 series, 113 have at least one remaining hit. There are 296 positives in 60,401 undisclosed pairs. The supplied and Morgan representations reproduce every ordered baseline selection against local review records. Repeated examination limits generalization.

Each outer training set supplies four inner [grouped folds](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.GroupKFold.html). Generate inner labels and features out of fold. Recompute disclosures, neighbors, prevalence and co-hit statistics for each split. Standardize on inner predictions with an SD floor of 0.01. Use the full outer training panel to generate query features. Only the five disclosed values enter query features. Outer outcomes enter evaluation. No tuning on the outer folds. Fixed choices reflect prior development experience. The union analysis uses its own connected components and population, so cross-population differences cannot estimate a treatment effect.

## P2–P3. Models

Let $b$ be the similarity-weighted mean squared inhibition fraction among up to five positive-similarity neighbors. Fall back to the training mean of squared fractions. For a disclosed positive assay $j$, let $n_j$ count training hits, $n_{jt}$ count joint hits and $p_t$ denote training prevalence. Average the following quantity over disclosed positives, falling back to $p_t$ if none exist.

$$
c_{jt}(k) = \frac{n_{jt}+k p_t}{n_j+k}.
$$

This is plug-in empirical Bayes shrinkage with fixed strength. For interior prevalence it gives the beta-binomial posterior mean with prior shapes $kp_t$ and $k(1-p_t)$. Endpoints use the limiting point mass. Reusing observations for prevalence prevents interpreting this as an independent prior. E0 averages $b$ and $c(1)$. E3 uses $c(10)$.

For the logistic comparisons use

$$
\operatorname{logit} P(Y_{it}=1\mid x_{it},u,v)=\alpha+x_{it}^{\mathsf T}\beta+u_t+v_{f(t)}.
$$

E1 uses E0 alone. E2 separates $b$ and $c(1)$. Both omit random effects. E4 adds target intercepts to E2. E5 adds family intercepts. E6 uses both effects with $b$, $c(10)$, prevalence, maximum similarity, effective neighbors and maximum disclosed inhibition. E7 permutes family assignments once with seed 31, preserving group sizes. Exact assay-name mapping gives 176 named assignments and a shared unknown level for the remainder. A shared unknown effect has no biological interpretation.

Independent normal priors have mean −4 and SD 5 for the intercept, mean zero and SD 2 for standardized slopes and mean zero and SD 1 for random effects. Random-effect SDs are fixed, with 0.5 and 2 sensitivity runs. The likelihood alone cannot separate nested intercepts. Positive prior precision gives a strictly convex penalized negative log likelihood, with Hessian $X^T W X+\Lambda$ and $W_{ii}=p_i(1-p_i)$. Fit the joint mode by [SciPy L-BFGS-B](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html) using stable logistic loss and analytic gradients. These are MAP predictions, conditional on fixed scales. No MCMC or variance-component estimation is implied. Dependence among assays and overlapping training sets limits the working Bernoulli likelihood.

## P4–P5. Ranking, calibration and uncertainty

| Development replay | E0 | E1 | E2 | E3 | E4 | E5 | E6 | E7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Supplied, 323 | 43 | 43 | 45 | 42 | 32 | 27 | 40 | 41 |
| Morgan, 323 | 41 | 41 | 43 | 40 | 28 | 25 | 39 | 41 |

E6 wins six and loses nine against E0 on supplied similarities. Its conditional success is 40/113 versus 43/113. Equal-series change is −3.13 percentage points. The pooled difference has a 95% series bootstrap interval of −5.24 to +2.74 points. E2 gains two cases in each representation, below the seven required. Gate A fails. Seven alone would still require the other gates.

| Population | Model | Brier | Log loss | Intercept | Slope |
|---|---|---:|---:|---:|---:|
| All pairs | E1 | 0.004863 | 0.029352 | −0.129 | 0.976 |
| All pairs | E6 | 0.004831 | 0.029307 | −0.938 | 0.731 |
| Fixed E0 top five | E1 | 0.033421 | 0.146058 | −1.071 | 0.600 |
| Fixed E0 top five | E6 | 0.032918 | 0.159814 | −1.483 | 0.408 |

Calibration diagnostics jointly regress observed labels on prediction logits. The primary Brier difference is −0.0000321 with a paired 95% interval of −0.0001067 to +0.0000241. Each bootstrap resamples whole groups 10,000 times with replacement and retains fixed predictions, without estimating training variance. See aggregate metrics for group deletion, alternative seed, reliability bins, sparse targets, coverage ordered by similarity and top-five overlap under prior changes. The union bound computed from E6 marginal estimates averages 0.0963 on E0 batches versus observed success 0.1331. This discrepancy flags calibration risk. No independence assumption or calibrated batch estimate follows. Gate B fails.

Draw 256 coefficient vectors per series and seed using the inverse Hessian at the mode as a Laplace covariance. Simulate conditionally independent held-out pair labels and compare total hits with the central 95% simulated range. Only 16/31 and 15/31 series fall inside for seeds 31 and 73. The original prior is overly diffuse. In the first series the seed-31 prior predictive median is 759.5 hits versus seven observed. An exploratory follow-up (E10) centers the intercept at −5.5 and the standardized E0 coefficient at +0.35. It shrinks the chemical/co-hit contrast and other features toward zero. The median falls to 28, but ranking yields only 35 successes and predictive coverage stays poor. These exploratory checks cannot certify posterior accuracy.

## P6–P8. Decision support

Assume one additional valid hit is sufficient, each assay costs one unit and each successful compound returns ten. D0 conducts all 1,615 tests. D1 (E8) follows the same order until success or exhaustion and uses 1,495 tests for the same 43 successful compounds. This saves 120 tests (7.43%) by construction. Successful compounds require a mean 2.21 tests to first hit. Discoveries per 100 tests increase from 2.66 to 2.88. D2 (E9) keeps the first test and, after a negative, adds the training change in smoothed prevalence conditional on that negative to remaining E0 scores. It uses 1,497 tests for 43 successes. This heuristic yields no additional savings.

If a round costs $r$ assay units per compound, D1 incurs 1,172 extra rounds compared with D0. Savings require $r<120/1172$. Shared plate scheduling changes this calculation. Stopping loses profiling information and cannot save assays already dispatched. Gate C supports optional D1 only. Defer Gaussian processes given poor predictive checks and the absence of independent confirmation.

## P9. Structural and source sensitivity

Union exclusion joins compounds connected at similarity 0.6 or higher in either space. All 366 ordered E0 batches match prior records. Across 118 components, E0 succeeds 91 times and E6 succeeds 90 times (seven wins and eight losses).

The separate [Anastassiadis panel](https://pmc.ncbi.nlm.nih.gov/articles/PMC3230241/) contains 107 retained compounds in 89 structure groups and 245 complete assays at 0.5 µM. Convert remaining percent activity to a clipped inhibition fraction for this replay only. Five disclosures leave 41 eligible compounds. E0 succeeds in 32 cases and E6 in 33 (two wins, one loss, paired interval −1.96 to +4.04 percentage points). The shuffled E7 also achieves 33. The earlier source-order baseline yields 33. Replaying with the same fingerprints and sorting training rows by parent SMILES before stable neighbor selection gives 32. Ties matter at this scale. The 0.3.1 study uses the latter order throughout. This is within-source refitting with provisional identity mapping at a different concentration. It cannot validate transport of a fitted PKIS1 model. No independent promotion claim follows.

Local input SHA-256 digests are `951E7DA737EC91F16CE4BE4F7AD8A0B2FA50E30C20790C698510352019200746` for `tmp/panel031/enzyme.npz` and `CEDC87002A1EE8C24C5A55742C7B2A26A9020CDDFBE6B18277B9920EB4F46D4E` for `tmp/rc-targets/mapping.tsv`. The four-panel run used a single BLAS thread. At the last resource sample it had consumed 651 CPU seconds and reached 204 MB peak working set. These are lower bounds for the full run.

## P10–P11. Reporting and reproduction

Gate D exposes the same ordered list and training counts in CLI, MCP and local HTML. For positive neighbor similarities $w$, effective count is $(\sum w)^2/\sum w^2$, or zero with no support. Shared policy selections are dependent. Counts are descriptive and separate from measured evidence. An empty selection has no active stopping rule.

Run from a checkout with the pinned reference, verified audit directory, target mapping and local study inputs. These private intermediates and row-level predictions are excluded from distributions. The synthetic invariants run without private files. Use a single BLAS thread for reproducibility.

```sh
uv sync --locked --all-extras --group audit --group study
uv run --no-sync pytest -q tests docs/v0.3.1/test_bayes.py
uv run --no-sync python docs/v0.3.1/bayes.py supplied90 morgan90 union60 enzyme
uv run --no-sync python docs/v0.3.1/metrics.py
uv run --no-sync python docs/v0.3.1/predictive.py
uv run --no-sync python docs/v0.3.1/predictive.py --shrink
```

The study uses SciPy and scikit-learn in a separate dependency group. [R brms](https://paulbuerkner.com/brms/reference/brmsfamily.html) is a possible independent Bernoulli model check. [Bioconductor limma](https://bioconductor.org/packages/release/bioc/html/limma.html) and its [Bioconda package](https://bioconda.github.io/recipes/bioconductor-limma/README.html) address expression models. [Kinase group classification](https://huggingface.co/isikz/kinase_mc_group_esm1b) has a different endpoint. These alternatives were excluded from runtime dependencies.
