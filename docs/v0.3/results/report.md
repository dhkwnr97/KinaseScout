# PKIS1 development study

Run 99332349a7524483897aca7e26528add · 62.5 s on CPU

The operating defaults remain square_blend and binary blend. KiRHub outcomes are sealed. Proxy results use canonical sequences without construct verification. Fixed-prediction intervals omit retraining and selection uncertainty.

| Split | Policy | Hits / n | Wins | Losses | Net | Macro pp | Paired 95% interval (pp) |
|---|---|---|---|---|---|---|---|
| supplied90 | square_blend | 43 / 323 | 0 | 0 | 0 | 0.00 | 0.00 to 0.00 |
| supplied90 | blend | 32 / 323 | 4 | 15 | -11 | -3.37 | -7.06 to 0.00 |
| supplied90 | krr_square | 39 / 323 | 4 | 8 | -4 | -4.05 | -4.18 to 1.33 |
| supplied90 | marginal | 35 / 323 | 10 | 18 | -8 | -5.30 | -7.55 to 2.22 |
| supplied90 | greedy | 34 / 323 | 10 | 19 | -9 | -5.87 | -8.26 to 2.23 |
| supplied90 | empirical_all | 45 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| supplied90 | proxy_onehot | 46 / 323 | 3 | 0 | 3 | 0.66 | 0.00 to 2.46 |
| supplied90 | proxy_mask | 44 / 323 | 2 | 1 | 1 | -2.80 | -0.96 to 1.84 |
| supplied90 | proxy_identity | 45 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| supplied90 | proxy_family | 46 / 323 | 3 | 0 | 3 | 0.66 | 0.00 to 2.46 |
| supplied90 | proxy_blosum | 45 / 323 | 3 | 1 | 2 | -2.57 | -0.72 to 2.21 |
| supplied90 | proxy_empirical | 45 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| supplied90 | proxy_positive_only | 45 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| morgan90 | square_blend | 41 / 323 | 0 | 0 | 0 | 0.00 | 0.00 to 0.00 |
| morgan90 | blend | 31 / 323 | 7 | 17 | -10 | -2.88 | -7.84 to 1.50 |
| morgan90 | krr_square | 40 / 323 | 5 | 6 | -1 | -3.20 | -2.08 to 1.57 |
| morgan90 | marginal | 37 / 323 | 11 | 15 | -4 | -4.26 | -6.07 to 2.94 |
| morgan90 | greedy | 35 / 323 | 11 | 17 | -6 | -5.19 | -7.10 to 2.80 |
| morgan90 | empirical_all | 43 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| morgan90 | proxy_onehot | 43 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| morgan90 | proxy_mask | 42 / 323 | 2 | 1 | 1 | -2.80 | -0.96 to 1.84 |
| morgan90 | proxy_identity | 43 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| morgan90 | proxy_family | 44 / 323 | 3 | 0 | 3 | 0.75 | 0.00 to 2.49 |
| morgan90 | proxy_blosum | 42 / 323 | 2 | 1 | 1 | -2.80 | -0.96 to 1.84 |
| morgan90 | proxy_empirical | 43 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |
| morgan90 | proxy_positive_only | 43 / 323 | 2 | 0 | 2 | 0.43 | 0.00 to 2.04 |

See decisions.tsv for eligibility, summary.json for stratified and placebo results, and docs/v0.3/RESULTS.md for reproduction.
