"""Research-only model B2. Use CPU affinity and sequential chains on the desktop."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import expit


def standardize(train, test):
    keep = np.flatnonzero(np.ptp(train, axis=0) > 0)
    x = train[:, keep]
    center = x.mean(axis=0)
    scale = x.std(axis=0)
    if len(keep) and keep[-1] == train.shape[1] - 1:
        center[-1], scale[-1] = 0, 1  # the final coordinate is the positive indicator
    spec = dict(kept=keep.tolist(), mean=center.tolist(), sd=scale.tolist())
    return (x - center) / scale, (test[:, keep] - center) / scale, spec


def integrate(eta, sigma):
    """Average the new-series logistic-normal integral across posterior draws."""
    nodes, weights = np.polynomial.hermite.hermgauss(24)
    return sum(
        w * expit(eta + 2**0.5 * t * sigma[:, None]).mean(axis=0)
        for t, w in zip(nodes, weights, strict=True)
    ) / np.sqrt(np.pi)


def sample(x, y, group, seed):
    import arviz as az
    import jax
    import numpyro as n
    import numpyro.distributions as dist
    from numpyro.infer import MCMC, NUTS

    n.enable_x64()
    unique, index = np.unique(group, return_inverse=True)

    def model(x, y, index):
        a = n.sample("a", dist.Normal(0, 1.5))
        b = n.sample("b", dist.Normal(0, 0.7).expand([x.shape[1]]).to_event(1))
        sigma = n.sample("sigma", dist.HalfNormal(0.5))
        u = n.sample("u", dist.Normal(0, 1).expand([len(unique)]).to_event(1))
        n.sample("event", dist.Bernoulli(logits=a + x @ b + sigma * u[index]).to_event(1), obs=y)

    fit = MCMC(
        NUTS(model, target_accept_prob=0.95),
        num_warmup=1000,
        num_samples=1000,
        num_chains=4,
        chain_method="sequential",
        progress_bar=False,
    )
    fit.run(jax.random.PRNGKey(seed), x, y.astype(int), index)
    summary = az.summary(
        az.from_dict(
            posterior={k: np.asarray(v) for k, v in fit.get_samples(group_by_chain=True).items()}
        ),
        kind="diagnostics",
        round_to="none",
    )
    stats = summary[["r_hat", "ess_bulk", "ess_tail"]].to_numpy()
    if not np.isfinite(stats).all():
        raise ValueError("Undefined chain diagnostics")
    info = dict(
        seed=seed,
        chains=4,
        warmup=1000,
        draws=1000,
        divergences=int(fit.get_extra_fields()["diverging"].sum()),
        max_rhat=float(stats[:, 0].max()),
        min_bulk=float(stats[:, 1].min()),
        min_tail=float(stats[:, 2].min()),
    )
    info["passed"] = (
        info["divergences"] == 0
        and info["max_rhat"] < 1.01
        and min(info["min_bulk"], info["min_tail"]) >= 400
    )
    return {k: np.asarray(v) for k, v in fit.get_samples().items()}, info


def infer(train, test, y, g, seed):
    x, z, spec = standardize(train, test)
    draws, info = sample(x, y, g, seed)
    eta = draws["a"][:, None] + draws["b"] @ z.T
    return integrate(eta, draws["sigma"]), dict(info, preprocessing=spec)


def simulate(path):
    rng = np.random.default_rng(50500)
    g = np.repeat(np.arange(12), 8)
    x = rng.normal(size=(len(g), 4))
    x = (x - x.mean(0)) / x.std(0)
    x = np.column_stack((x, rng.binomial(1, 0.3, len(g))))
    report = {"replicates": [], "prior": {}}
    for scale in (0.5, 1.0, 2.0):
        a = rng.normal(0, 1.5 * scale, (1000, 1))
        b = rng.normal(0, 0.7 * scale, (1000, 5))
        u = rng.normal(size=(1000, 12))
        s = np.abs(rng.normal(0, 0.5 * scale, (1000, 1)))
        p = expit(a + b @ x.T + s * u[:, g])
        report["prior"][str(scale)] = dict(
            extreme=float(((p < 0.01) | (p > 0.99)).mean()),
            count_quantiles=np.quantile(rng.binomial(1, p).sum(1), [0.05, 0.5, 0.95]).tolist(),
        )
    for i in range(4):
        a = rng.normal(0, 1.5)
        b = rng.normal(0, 0.7, 5)
        s = abs(rng.normal(0, 0.5))
        p = expit(a + x @ b + s * rng.normal(size=12)[g])
        y = rng.binomial(1, p)
        draws, info = sample(x, y, g, 50600 + i)
        # Thin within chains to reduce autocorrelation for the smoke-test ranks.
        ranks = {
            k: (draws[k][::20] < v).sum(axis=0).tolist()
            for k, v in {"a": a, "b": b, "sigma": s}.items()
        }
        report["replicates"].append(dict(info, hits=int(y.sum()), n=len(y), ranks_of_200=ranks))
        print(info, flush=True)
        with (path / f"sbc-{i}.json").open("x") as f:
            json.dump(report, f, indent=2, allow_nan=False)


if __name__ == "__main__":
    simulate(Path(sys.argv[1]))
