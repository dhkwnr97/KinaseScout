"""Exercise the installed CPU fallback, with Python sockets disabled during analysis."""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

from kinasescout import reference, service


def main(path, out):
    out.mkdir(parents=True)
    calls = []

    def block(event, args):
        if event.startswith("socket."):
            calls.append(event)
            raise RuntimeError("Network path in offline fallback")

    sys.addaudithook(block)
    panel = reference.load(path)
    key = "11959682"
    ix = panel.compounds.index(key)
    train = np.arange(len(panel.compounds)) != ix
    leaders = np.lexsort((panel.assays, -panel.hits[train].mean(0)))[:5]
    fixtures = {"D0": [], "D1": [panel.assays.index("AKT2")], "D5": leaders}
    rows = {}
    for mode, visible in fixtures.items():
        case = out / mode
        service.initialize(case, panel, key)
        with (case / "observations.csv").open("a") as stream:
            for j in visible:
                stream.write(f"query,{panel.assays[j]},1,{100 * panel.activity[ix, j]},fixture,1\n")
        times = []
        expected = None
        for i in range(105):
            start = time.perf_counter()
            summary = service.inspect(case, panel)
            result = service.run(case, panel, out / "reports", expected_id=summary["input_id"])
            elapsed = time.perf_counter() - start
            plan = result["assay_plan"]
            picks = plan["ordered_assays"]
            if (
                result["probability"] is not None
                or plan["batch_probability"] is not None
                or len(set(picks)) != 5
                or set(picks) & {panel.assays[j] for j in visible}
                or (expected is not None and picks != expected)
            ):
                raise ValueError("Unsafe or inconsistent fallback")
            expected = picks
            if i >= 5:
                times.append(elapsed)
        rows[mode] = dict(
            calls=len(times),
            p95_s=float(np.quantile(times, 0.95)),
            selected=expected,
            probability=None,
        )
    data = dict(fallback="square_blend", socket_events=calls, warmup=5, results=rows)
    (out / "performance.json").write_text(json.dumps(data, indent=2))
    print(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("reference", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.reference, args.out)
