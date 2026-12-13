"""Freeze held-out selections then score. Exploratory only, no release registration."""

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from prepare import PREP, D

from kinasescout import reference
from kinasescout.pockets import gram, kernels, shuffles
from kinasescout.research.gates import effects
from kinasescout.research.gnn import ridge
from kinasescout.research.inputs import REF, read_table, require, save, sha, verify
from kinasescout.research.replay import predict_fold, splits


def models():
    rows = read_table(D.parent / "rc-targets/mapping.tsv")
    info = read_table(PREP / "domains.tsv")
    vectors = np.load(PREP / "embedding.npy")
    out = {}
    for label, flags in [
        ("all", [True] * len(info)),
        ("unique", [r["unique"] == "True" for r in info]),
    ]:
        ix = np.array([int(r["i"]) for r in info])[flags]
        fam = [rows[i]["family"] for i in ix]
        k = kernels([rows[i]["pocket"] for i in ix], fam)
        k["esm"] = gram(vectors[flags, 0])
        k["domain"] = gram(vectors[flags, 1])
        for name, g in k.items():
            out[label + "_" + name] = (ix, g)
        out[label + "_empirical"] = (ix, None)
        if label == "all":
            for j, g in enumerate(shuffles(k["esm"], fam, [rows[i]["uniprot"] for i in ix])):
                out[f"esm_perm{j:03d}"] = (ix, g)
    return out


def run(folder, review=False):
    feat_dir = Path("tmp/neural-clean") if review else PREP
    panel = reference.load(Path(REF))
    clean = verify(D.parent / "rc-audit")["primary"]["groups"]
    ids = np.array(panel.compounds)
    features = [dict(np.load(feat_dir / f"features{seed}.npz")) for seed in (11, 29, 47)]
    direct = np.load(PREP / "direct.npy")
    models_all = {} if review else models()
    folder.mkdir(parents=True)
    save(
        folder / "manifest.json",
        dict(
            status="exploratory",
            files={p.name: sha(p) for p in PREP.iterdir() if p.is_file()},
            scripts={p.name: sha(p) for p in Path(__file__).parent.glob("*.py")},
            seeds=[11, 29, 47],
            epochs=30 if review else 5,
            direct_epochs=5,
            features={p.name: sha(p) for p in feat_dir.glob("*.npz")},
        ),
    )
    dest = folder / "predictions.jsonl"
    with dest.open("w") as f:
        for split, groups, s, cutoff in splits(panel, clean):
            if split not in ("supplied90", "morgan90", "union60"):
                continue
            active = {k: v for k, v in models_all.items() if split != "union60" or "_perm" not in k}
            for g in np.unique(groups[groups != ""]):
                tr = np.flatnonzero((groups != g) & (groups != ""))
                tr = tr[np.argsort(ids[tr])]
                te = np.flatnonzero(groups == g)
                z = panel.activity[tr] ** 2
                chem = {}
                for name in features[0]:
                    bs = [ridge(feat[name][tr], feat[name][te], z) for feat in features]
                    chem[name] = np.mean(bs, axis=0)
                    if name == "gnn":
                        for seed, b in zip((11, 29, 47), bs, strict=True):
                            chem[f"seed{seed}"] = b
                if split != "union60":
                    chem["direct_graph"] = direct[:, te].mean(0)

                def reveal(o, te=te):
                    return panel.activity[np.ix_(te, o)]

                o, u, recs = predict_fold(
                    panel.activity[tr],
                    s[np.ix_(tr, tr)],
                    groups[tr],
                    s[np.ix_(te, tr)],
                    reveal,
                    panel.assays,
                    cutoff,
                    active,
                    False,
                    chem,
                )
                for rec in recs:
                    i = int(te[rec.pop("query")])
                    f.write(
                        json.dumps(
                            dict(split=split, group=str(g), i=i, o=o, **rec), allow_nan=False
                        )
                        + "\n"
                    )
            print(split, flush=True)
    checksum = sha(dest)
    (folder / "frozen.sha256").write_text(checksum)
    summary = defaultdict(dict)
    data = defaultdict(lambda: defaultdict(dict))
    with dest.open() as f:
        for line in f:
            r = json.loads(line)
            key = (r["group"], r["i"])
            data[r["split"]][r["policy"]][key] = int(panel.hits[r["i"], r["picks"]].any())
    require(sha(dest) == checksum, "predictions changed")
    for split, methods in data.items():
        ref = methods["square_blend"]
        require(
            sum(ref.values()) == {"supplied90": 43, "morgan90": 41, "union60": 91}[split],
            "baseline drift",
        )
        null = []
        for name, rows in methods.items():
            require(list(rows) == list(ref), "unpaired")
            if "_perm" in name:
                null.append(sum(rows.values()))
                continue
            record = dict(n=len(rows), success=sum(rows.values()))
            if split != "union60":
                controls = ["square_blend"]
                if name == "gnn":
                    controls.extend(["direct_graph", "random_graph", "fp_mlp", "morgan_ridge"])
                if name.endswith("_esm"):
                    controls.extend(
                        [name.replace("_esm", "_" + k) for k in ("onehot", "domain", "family")]
                    )
                for c in controls:
                    record[c] = effects(
                        list(methods[c].values()), list(rows.values()), [g for g, i in ref]
                    )
            summary[split][name] = record
        if null:
            summary[split]["shuffle"] = dict(
                count=len(null), q95=int(np.quantile(null, 0.95, method="higher")), scores=null
            )
    save(folder / "summary.json", summary)


if __name__ == "__main__":
    review = "--clean" in sys.argv
    run(D.parent / ("neural-reviewed" if review else "neural-study"), review)
