"""Exploratory CPU pretraining and frozen controls. No PKIS outcomes used."""

import sys
import time
from pathlib import Path

import numpy as np
from prepare import PREP

from kinasescout.research.graph import Fingerprint, Graph, encode, features, fit, torch
from kinasescout.research.inputs import save, sha

clean = "--clean" in sys.argv
if clean:
    PREP = Path("tmp/neural-clean")
torch.set_num_threads(3)
data = np.load(PREP / "train.npz", allow_pickle=False)
train = encode(data["parents"])
queries = encode(data["queries"])
tr = np.flatnonzero(data["tr"])
va = np.flatnonzero(~data["tr"])
y = data["y"]
scores = {}
start = time.monotonic()
for seed in (11, 29, 47):
    torch.manual_seed(seed)
    g = Graph()
    f = Fingerprint()
    result = {
        "random_graph": features(g, queries),
        "morgan_ridge": np.stack([x[3].numpy() for x in queries]).astype(float),
    }
    for name, model in [("fp_mlp", f), ("gnn", g)]:
        loss = fit(model, train, y, tr, va, epochs=30 if clean else 5, seed=seed)
        if clean:
            from safetensors.torch import save_file

            save_file(model.state_dict(), str(PREP / f"{name}{seed}.safetensors"))
        result[name] = features(model, queries)
        scores[str(seed) + name] = loss
        print(seed, name, loss, time.monotonic() - start, flush=True)
    np.savez(PREP / f"features{seed}.npz", **result)
    save(
        PREP / "validation.json",
        dict(loss=scores, seconds=time.monotonic() - start, source=sha(PREP / "train.npz")),
    )
