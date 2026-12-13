"""Direct-training control, primary folds only."""

from pathlib import Path

import numpy as np
from prepare import PREP, D

from kinasescout import reference
from kinasescout.research.gnn import ridge
from kinasescout.research.graph import Graph, encode, features, fit, torch
from kinasescout.research.inputs import REF, verify

torch.set_num_threads(3)
panel = reference.load(Path(REF))
labels = verify(D.parent / "rc-audit")["primary"]["groups"]
groups = np.array([labels.get(c, "") for c in panel.compounds])
graphs = encode(np.load(PREP / "train.npz")["queries"])
scores = np.zeros((3, *panel.activity.shape))
for group in sorted(set(groups) - {""}):
    tr = np.flatnonzero((groups != "") & (groups != group))
    tr = tr[np.argsort(np.array(panel.compounds)[tr])]
    test = np.flatnonzero(groups == group)
    last = max(groups[tr].tolist())
    z = panel.activity[tr] ** 2
    mask = groups[tr] == last
    for j, seed in enumerate((11, 29, 47)):
        torch.manual_seed(seed)
        g = Graph()
        fit(
            g,
            [graphs[i] for i in tr],
            z,
            np.flatnonzero(~mask),
            np.flatnonzero(mask),
            epochs=5,
            seed=seed,
        )
        vec = features(g, graphs)
        scores[j, test] = ridge(vec[tr], vec[test], z)
    print(group[:2], flush=True)
np.save(PREP / "direct.npy", scores)
