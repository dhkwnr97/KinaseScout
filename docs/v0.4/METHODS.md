# Statistical specification for 0.4.0

[Results and reproduction](README.md) · [Profile implementation](../../src/kinasescout/profiles.py) · [Evaluation](../../src/kinasescout/research/bayesian.py)

## Ranking

Let $X$ contain complete reference fractions and $Y=\mathbf 1[X\geq0.90]$. The measured query columns are $O$ and the eligible unmeasured columns are $U$. The operational split removes all query-linked components before any fit. Assay ID breaks ties. The [default score](../methods.md) is $B_j=(Q_j+C_j)/2$, with squared chemical neighbor evidence $Q_j$ and smoothed co-activity $C_j$.

For a budget $k$, the study measures whether the selected set contains any remaining hit. Sorting by valid marginal probabilities would maximize the expected number of hits. Maximizing the chance of at least one hit generally also depends on their joint distribution. Our scores are ranking statistics. They carry no such optimality guarantee.

### Anchored stack

Transform fractions with $T=\operatorname{logit}(\operatorname{clip}(X,0.005,0.995))$. For training similarity matrix $K$, set $A=(K+3I)^{-1}$, $v=A\mathbf 1$ and $P=A-vv^\mathsf{T}/(\mathbf 1^\mathsf{T}v)$. An unpenalized intercept and kernel coefficients give

$$
\beta_0=\frac{v^\mathsf{T}T}{\mathbf 1^\mathsf{T}v},\qquad
\alpha=PT,\qquad m(q)=\beta_0+K_{q,T_{\rm train}}\alpha .
$$

For each group $G$, solve $P_{GG}R_G=\alpha_G$. This block deletion identity follows by eliminating the retained rows and intercept from the augmented ridge system. The test suite compares it with refitting each reduced system. An intercept fitted once on all outcomes and held fixed during deletion would leak group information into residuals.

Let $V$ be the sample covariance of $R$. Use $\Sigma=0.7V+0.3\operatorname{diag}(\max(V_{jj},10^{-8}))$. This fixed shrinkage is a design choice. Following the [conditional Gaussian identities](https://gaussianprocess.org/gpml/chapters/RW2.pdf), compute

$$
W=\Sigma_{UO}\Sigma_{OO}^{-1},\qquad
d_j^2=\max(10^{-10},\Sigma_{jj}-W_{j:}\Sigma_{Oj}),\qquad
z_j=\frac{W_{j:}(t_{q,O}-m_O(q))}{d_j}.
$$

The model treats continuous logit measurements as approximately Gaussian. Uncertainty in fitted coefficients and covariance is omitted. Fix the observed and candidate masks, divide the remaining reference groups among four deterministic folds, then refit both baseline and Gaussian channels on each fold's complement. Each pseudo-query supplies its measured values. Its hidden labels enter only as responses for fitting the stack. For the outer replay, the disclosure mask itself comes from outer training frequencies. The inner regression is conditional on that mask.

Define $a_j=\Phi^{-1}(\operatorname{clip}(B_j,10^{-8},1-10^{-8}))$. Fit a [stacked model](https://doi.org/10.1016/S0893-6080(05)80023-1) on the cross-fitted pairs with linear predictor $\eta=\alpha_0+b a_j+c z_j$. Minimize

$$
\sum_{ij}[\log(1+\exp(\eta_{ij}))-Y_{ij}\eta_{ij}]+\frac{b^2+c^2}{2},
\qquad b,c\geq0.
$$

The optimizer enforces both constraints jointly. Interpret the penalty as independent unit half-normal priors on the slopes and a flat intercept prior under a working Bernoulli likelihood. Correlated responses limit that likelihood. The ranking uses the penalized point estimate $b a_j+c z_j$, omitting the common intercept. This is an adaptation of the proposed empirical weighting scheme. Its coefficients are neither a posterior sample nor a calibrated batch probability.

The report gives $b a_j$ and each summand $c W_{jo}(t_{qo}-m_o)/d_j$. These terms decompose the shift while holding the fitted model fixed. A disclosure can also influence $C_j$ and the fitted weights, so a signed term is not the total effect of removing an observation. A prevalence-only anchor $(Q_j+p_j)/2$ can differ from the actual baseline when a disclosed assay is positive. We use the full baseline and return the original ordering explicitly when the adjustment is inactive.

### Profile kernel

Map each disclosed reference column to normal scores. For a tied block spanning the empirical probability interval $(l,u]$, use $[\phi(\Phi^{-1}(l))-\phi(\Phi^{-1}(u))]/(u-l)$. Interpolate between block scores for the query and clamp outside the reference range. With unit bandwidth,

$$
w_i=\exp(-\|Z_{iO}-Z_{qO}\|^2/2),\qquad
C_j^*=\frac{\sum_i w_iY_{ij}+p_j}{1+\sum_i w_i},\qquad
S_j=(Q_j+C_j^*)/2 .
$$

The profile mass is $\sum_i w_i$. This kernel smoother uses one prevalence pseudo-observation. Its weights are data-dependent. The observed scale and the number of disclosures influence concentration. Twin is an independent option and never an automatic substitute.

## Paired Bayesian evaluation

Use fixed out-of-group predictions for the same rows and masks. A rescue contributes +1, a lost success −1 and all other pairs zero. For cluster sums $D_g$ and sizes $n_g$, adapt [Rubin's Bayesian bootstrap](https://people.eecs.berkeley.edu/~jordan/sail/readings/rubin.pdf) to clusters.

$$
w\sim\operatorname{Dirichlet}(\mathbf 1),\qquad
\Delta=\frac{\sum_g w_gD_g}{\sum_g w_g n_g}.
$$

Use 20,000 draws, seed 20261216. Report empirical differences separately from posterior means, since the expectation of a ratio can differ from the ratio of expectations. Equal-tailed intervals and probabilities describe uncertainty over observed groups. They omit retraining and selection uncertainty. For a degenerate contrast the probabilities are unavailable. If all nonzero group sums share one sign, the bootstrap cannot generate the opposite sign. Such a panel cannot pass the individual screen. Fixed net-win cutoffs also depend on the number of discordances. With 35 independent fair discordances the chance of at least seven net wins is $\sum_{w=21}^{35}\binom{35}{w}2^{-35}=0.15525233$. Related compounds need not have independent signs.

### Between-panel model

For each policy and denominator, use the empirical contrast $y_p$ and the cluster bootstrap SD $s_p$ as inputs to an approximate [normal random-effects synthesis](https://www.jstatsoft.org/article/view/v093i06).

$$
y_p\mid\mu,\tau\sim N(\mu,s_p^2+\tau^2),\quad
\mu\sim N(0,0.15^2),\quad \tau\sim\operatorname{HalfNormal}(0.10).
$$

Let $v_p=s_p^2+\tau^2$, $V_\mu=(0.15^{-2}+\sum_p v_p^{-1})^{-1}$ and $m_\mu=V_\mu\sum_p y_p/v_p$. Conditional on $\tau$, the posterior mean parameter has distribution $N(m_\mu,V_\mu)$, while a new latent panel effect has distribution $N(m_\mu,V_\mu+\tau^2)$. Integrate the common mean analytically. Weight 256 Gauss–Legendre nodes on $[0,\max(2,10\sigma_\tau)]$ by the quadrature weights times

$$
\sqrt{V_\mu}\prod_p v_p^{-1/2}
\exp\left[-\frac{1}{2}\left(\frac{\tau^2}{\sigma_\tau^2}+
\frac{m_\mu^2}{0.15^2}+\sum_p\frac{(y_p-m_\mu)^2}{v_p}\right)\right].
$$

For narrower inputs, subdivide by factors of ten near zero and use the same rule on each interval, scaling weights by interval width. Mix the conditional normal CDFs to obtain intervals and probabilities. The normal approximation is unbounded and can be poor for sparse differences. The test suite checks a small example independently with two-dimensional adaptive integration. The 95% benefit and 10% harm screen uses a two-point loss margin. It prompts review only. Panel-level screens use the paired distribution, while synthesis compares the population mean and a new latent effect. These posterior summaries are conditional on the assumptions and are not frequentist error guarantees.

## Calibration diagnostic

Use four grouped inner folds to recompute disclosures and default sets on training complements. Fit a second regularized logistic model to the event of any additional hit, using the top score and mean of the five selected scores. Use a smoothed constant $(h+0.5)/(n+1)$ for comparison and as a fallback on an unsupported fit. Evaluate outer predictions on all rows, including cases without remaining hits. Report the mean squared probability error (Brier score) and the sample-weighted absolute gap in ten equal-width bins (ECE). [Calibration curves](https://scikit-learn.org/stable/modules/calibration.html) can reveal gaps that average probabilities conceal. These diagnostics neither assume independent selected assays nor treat their scores as probabilities.
