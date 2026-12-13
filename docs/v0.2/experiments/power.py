"""IID planning only. Integrate exact two-sided conditional McNemar rejection over discordance."""

import csv
from pathlib import Path

import numpy as np


def next_pmf(old, p):
    z = np.zeros(len(old) + 1)
    z[1:] += p * old
    z[:-1] += (1 - p) * old
    return z


def power_curve(q, delta, max_n=1600):
    if not 0 < delta <= q <= 1:
        raise ValueError("Need 0 < delta <= q <= 1")
    p = (q + delta) / (2 * q)
    null = alt = discordant = np.ones(1)
    conditional = np.zeros(max_n + 1)
    power = np.zeros(max_n + 1)
    for m in range(1, max_n + 1):
        null = next_pmf(null, 0.5)
        alt = next_pmf(alt, p)
        tail = null.cumsum()
        reject = 2 * np.minimum(tail, tail[::-1]) <= 0.05
        conditional[m] = alt[reject].sum()
        discordant = next_pmf(discordant, q)
        power[m] = discordant @ conditional[: m + 1]
    return power


if __name__ == "__main__":
    out = Path("docs/v0.2/experiments/run")
    out.mkdir(parents=True, exist_ok=True)
    with (out / "power.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["discordance", "true_effect", "n_first_80pct", "power_n92", "power_n366", "power_n920"]
        )
        for d, qs in [(0.03, [0.05, 0.1, 0.15]), (0.05, [0.1, 0.15, 0.2])]:
            for q in qs:
                power = power_curve(q, d)
                assert power[5] == 0
                n = np.flatnonzero(power >= 0.8)[0]
                writer.writerow([q, d, n, *np.round(power[[92, 366, 920]], 6)])
