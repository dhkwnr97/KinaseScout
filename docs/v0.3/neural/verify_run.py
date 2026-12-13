"""Verify all paired outcomes independently from prediction files and audit split boundaries."""

import json
from collections import Counter
from pathlib import Path

import numpy as np

from kinasescout import reference
from kinasescout.research.curation import Chemistry
from kinasescout.research.inputs import REF, read_table, require, save, sha
from kinasescout.research.replay import splits

panel = reference.load(Path(REF))
base = Path("tmp")
prep = base / "neural-prep"
clean = base / "neural-clean"
drugs = read_table(prep / "crosswalk.tsv")
require(len({r["CID"] for r in drugs}) == 92, "duplicate drug")
blocked = Chemistry([*panel.structures.values(), *(r["SMILES"] for r in drugs)])
data = np.load(clean / "train.npz")
groups = [set(), set()]
for parent, train in zip(data["parents"], data["tr"], strict=True):
    reason, (_, key, sc, sim) = blocked.reject(parent)
    require(reason is None, "overlap")
    groups[int(train)].add(sc or key[:14])
require(not groups[0].intersection(groups[1]), "scaffold overlap")
require(
    sha(base / "neural-data/model.safetensors")
    == "e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0",
    "weights changed",
)
labels = json.loads((base / "rc-audit/manifest.json").read_bytes())["primary"]["groups"]
assignments = {
    s: g for s, g, _, _ in splits(panel, labels) if s in ("supplied90", "morgan90", "union60")
}
counts = {}
for experiment in ("neural-study", "neural-reviewed"):
    folder = base / experiment
    pred = folder / "predictions.jsonl"
    require(sha(pred) == (folder / "frozen.sha256").read_text(), "prediction hash")
    outcome = Counter()
    total = Counter()
    expected = json.loads((folder / "summary.json").read_bytes())
    masks = {}
    with pred.open() as f:
        for line in f:
            r = json.loads(line)
            s = r["split"]
            i = r["i"]
            method = r["policy"]
            require(assignments[s][i] == r["group"] and r["group"] != "", "wrong split")
            if (s, r["group"]) not in masks:
                g = assignments[s]
                train = (g != r["group"]) & (g != "")
                masks[s, r["group"]] = np.lexsort((panel.assays, -panel.hits[train].mean(0)))[
                    :5
                ].tolist()
            require(
                r["o"] == masks[s, r["group"]]
                and not set(r["o"]) & set(r["picks"])
                and len(set(r["picks"])) == 5,
                "disclosure or budget",
            )
            outcome[s, method] += int(panel.hits[i, r["picks"]].any())
            total[s, method] += 1
    for (s, method), hits in outcome.items():
        require(total[s, method] == (366 if s == "union60" else 323), "denominator")
        value = (
            expected[s]["shuffle"]["scores"][int(method[-3:])]
            if "_perm" in method
            else expected[s][method]["success"]
        )
        require(hits == value, "score mismatch")
    counts[experiment] = sum(total.values())
save(
    base / "neural-verification.json",
    dict(
        files={p.name: sha(p) for p in (base / "neural-data").glob("*") if p.is_file()},
        predictions=counts,
        scaffold_intersection=0,
        blocked_overlap=0,
    ),
)
print(counts)
