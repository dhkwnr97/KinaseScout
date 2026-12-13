"""Optional 3D sensitivity on the same mg60 groups as probe.py."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import probe
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

from kinasescout import policies, reference


def signature(parent, seed):
    mol = Chem.AddHs(parent)
    cfg = AllChem.ETKDGv3()
    cfg.randomSeed = seed
    cfg.numThreads = 2
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=3, params=cfg))
    if not ids or not AllChem.MMFFHasAllMoleculeParams(mol):
        return np.full(60, np.nan), 0
    results = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=2, maxIters=500)
    heavy = Chem.RemoveHs(mol)
    items = [
        rdMolDescriptors.GetUSRCAT(heavy, confId=k)
        for k, (status, _) in zip(ids, results, strict=True)
        if status == 0
    ]
    return (np.mean(items, axis=0), len(items)) if items else (np.full(60, np.nan), 0)


def main():
    ap = ArgumentParser()
    ap.add_argument("--reference", type=Path, default=Path("data/raw/informers-1.0.2/data"))
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    p = reference.load(args.reference)
    a = probe.read_matrix(args.reference, p)
    m, _, _ = probe.chemistry.morgan(p, p.structures[p.compounds[0]])
    mols = probe.parents(p)
    group = policies.components(m, 0.6)
    rows = []
    for seed in [20261213, 11, 29, 47]:
        desc, converged = zip(*(signature(mol, seed) for mol in mols), strict=True)
        z = np.array(desc)
        u = 1 / (1 + np.abs(z[:, None] - z[None, :]).mean(axis=-1))
        u = np.where(np.isfinite(u), u, m)
        for space, s in [("M", m), ("U", u), ("MU", (m + u) / 2)]:
            found = dict(blend=0, square=0, square_blend=0)
            eligible = 0
            for i, g in enumerate(group):
                tr = np.flatnonzero(group != g)
                tr = tr[np.argsort(np.array(p.compounds)[tr])]
                y = p.hits[tr]
                order = np.lexsort((p.assays, -y.mean(0)))
                obs, cand = order[:5], order[5:]
                b = policies.rank(
                    y, s[i, tr], {j: p.hits[i, j] for j in obs}, list(cand), p.assays, 5
                )
                sq = probe.near(s[i, tr], a[tr] ** 2)
                scores = dict(
                    blend=b.scores["blend"], square=sq, square_blend=(sq + b.scores["cohit"]) / 2
                )
                eligible += int(p.hits[i, cand].any())
                for key, val in scores.items():
                    order = cand[np.lexsort((np.asarray(p.assays)[cand], -val[cand]))]
                    found[key] += int(p.hits[i, order[:5]].any())
            assert eligible == 133
            if space == "M":
                assert list(found.values()) == [70, 87, 90]
            rows.append(
                dict(
                    seed=seed,
                    space=space,
                    eligible=eligible,
                    **found,
                    **{f"converged_{i}": converged.count(i) for i in range(4)},
                )
            )
        print(rows[-1], flush=True)
    probe.save_csv(args.out, "shape.csv", rows)


if __name__ == "__main__":
    main()
