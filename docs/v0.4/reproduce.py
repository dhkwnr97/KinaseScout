"""Reproduce the release study or recompute its synthesis from aggregate files."""

import argparse
import json
from pathlib import Path

import numpy as np

from kinasescout import reference
from kinasescout.research.bayesian import synthesis
from kinasescout.research.inputs import verify
from kinasescout.research.panels import load_panel
from kinasescout.research.profile_replay import POLICIES, replay
from kinasescout.research.replay import splits

SERIES = ("P1c", "P2F", "P3s", "P4s", "P6", "P7")
PROXIES = ("P8", "P9")


def summarize(results):
    """Never count alternate splits, dose replicates or shared potency blocks as new panels."""
    summary = {}
    for policy in POLICIES:
        for endpoint in ("all", "eligible"):
            records = [results[k]["comparisons"][policy][endpoint] for k in SERIES]
            y = [r["difference"] for r in records]
            se = [r["sd"] for r in records]
            if None in se:
                raise ValueError("At least one comparison has no usable uncertainty estimate.")
            excluded = {
                key: synthesis(y[:i] + y[i + 1 :], se[:i] + se[i + 1 :])
                for i, key in enumerate(SERIES)
            }
            summary[f"{policy}_{endpoint}"] = {
                "panels": SERIES,
                "primary": synthesis(y, se),
                "prior_sensitivity": {str(s): synthesis(y, se, tau_scale=s) for s in (0.05, 0.20)},
                "omit_one": excluded,
            }
    return summary


def run(args):
    panel = reference.load(args.reference)
    yield "fixed040", replay(panel)
    if args.audit:
        clean = verify(args.audit)["primary"]["groups"]
        for label, groups, sim, _ in splits(panel, clean):
            if label not in ("supplied90", "morgan90"):
                continue
            keep = np.flatnonzero(groups != "")
            subset = reference.Panel(
                label,
                np.array(panel.compounds)[keep].tolist(),
                panel.assays,
                panel.hits[keep],
                sim[np.ix_(keep, keep)],
                panel.hashes,
                activity=panel.activity[keep],
            )
            yield label, replay(subset, series=groups[keep], author_only=True)
    if args.panels:
        for key in SERIES + PROXIES:
            data, groups = load_panel(args.panels, key)
            yield key, replay(data, series=groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--audit", type=Path)
    parser.add_argument("--panels", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.reference is None:
        if args.panels or args.audit or args.out:
            parser.error("Supply --reference to run new replays.")
        results = json.loads(Path(__file__).with_name("results.json").read_text(encoding="utf-8"))
        print(json.dumps(summarize(results), indent=2, allow_nan=False))
        return
    if not args.out:
        parser.error("Supply a fresh --out path for the aggregate JSON.")
    results = {}
    for tag, result in run(args):
        results[tag] = result
        print(tag, result["compounds"], result["eligible"], result["success"], flush=True)
    if args.panels:
        results["synthesis"] = summarize(results)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(results, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
