"""CPU-only shape and finiteness check. Never trains on external records or reads PKIS labels."""

import csv
import gzip
import json
from pathlib import Path

from kinasescout.research.external import quantitative
from kinasescout.research.graph import Fingerprint, Graph, encode, torch
from kinasescout.research.inputs import require, sha

if __name__ == "__main__":
    path = Path("data/raw/kinase-modelling-main/data/kinase200.csv.gz")
    require(
        sha(path) == "d55b113315bbbed0de7d726d3171b58cbb1468967375a574c54aef217c99ff29",
        "Unpinned source",
    )
    samples = {}
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f):
            if quantitative(row) and "." not in row["SMILES"]:
                samples.setdefault(row["connectivity"], row["SMILES"])
            if len(samples) == 64:
                break
    torch.manual_seed(11)
    torch.set_num_threads(1)
    x = encode(samples.values())
    with torch.no_grad():
        for model in (Graph(), Fingerprint()):
            features = model.eval()(x)
            require(
                features.shape == (64, 128) and torch.isfinite(features).all(),
                "Invalid hidden states",
            )
            print(
                json.dumps(
                    dict(
                        encoder=type(model).__name__,
                        shape=list(features.shape),
                        torch=torch.__version__,
                        training=False,
                        success=None,
                    )
                )
            )
