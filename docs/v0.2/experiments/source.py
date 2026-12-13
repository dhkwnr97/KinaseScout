"""PKIS development data only. Requires the source archive and the PKIS heatmap."""

import csv
import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import openpyxl
import probe
from rdkit import Chem, rdBase

from kinasescout import reference

RAW = "d708ed8330bc20426e0a28f1e5b61b4bddc77180aceab263fdc333fb0f97337a"
GZ = "81d7f9f82f7ee8e6b0f38dafe523da7254aaabe9449758a056372511d7868ad0"
BOOK = "b3da1e71367f36f1baa9f78bc7a3d88b7a1e3df65bc707877c0e02ca84c007c3"
LOW = "27bfdb0cd189db06c1d3311ef98b9292bf4bd3e9ccbc4c35add9073c1018fe96"


def norm(name):
    return re.sub("[^a-z0-9]", "", name.lower())


def align(p, folder, book_path, out):
    raw_dir = folder / "original_data/pkis1"
    path = raw_dir / "pkis1_1uM_raw.csv"
    low_path = raw_dir / "pkis1_0.1uM_raw.csv"
    assert reference.digest(low_path.read_bytes()) == LOW
    with low_path.open() as f:
        rdr = csv.reader(f)
        low_hdr = next(rdr)[1:]
        low_raw = {r[0]: r[1:] for r in rdr}
    zpath = raw_dir / "PKIS_screening_data.csv.gz"
    for file, sha in [(path, RAW), (zpath, GZ), (book_path, BOOK)]:
        assert reference.digest(file.read_bytes()) == sha
    with path.open() as f:
        rdr = csv.reader(f)
        hdr = next(rdr)[1:]
        raw = {r[0]: r[1:] for r in rdr}
    names = defaultdict(set)
    assay = {}
    smiles = {}
    with gzip.open(zpath, "rt", encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            t = r["ASSAY"]
            if (" 1 uM" not in t and " 0.1 uM" not in t) or "Nanosyn" not in t:
                continue
            key = r["CHEMBL_ID"]
            names[key].add(r["COMPOUND_NAME"])
            smiles[key] = r["SMILES"]
            lab = (
                t.split(" mean inhibition")[0]
                .replace(" mutant", "")
                .replace(" (splice variant)", "")
            )
            assay[r["ASSAY_CHEMBL_ID"]] = norm(lab)
    columns = {assay[k.split("_")[-1]]: i for i, k in enumerate(hdr)}
    assert len(columns) == 224
    jj = [columns[norm(s)] for s in p.assays]
    assert len(set(jj)) == 192

    def inchikey(s):
        return Chem.MolToInchiKey(Chem.MolFromSmiles(s))

    with rdBase.BlockLogs():
        rev = {inchikey(s): k for k, s in smiles.items()}
        assert len(rev) == 366
        special = {"70682205": "CHEMBL1909346", "70696859": "CHEMBL1909348"}
        ids = [special[i] if i in special else rev[inchikey(p.structures[i])] for i in p.compounds]
        for i, k in special.items():
            assert inchikey(p.structures[i])[:14] == inchikey(smiles[k])[:14]
    assert len(set(ids)) == 366
    x = np.array([[float(raw[k][j]) if raw[k][j] else np.nan for j in jj] for k in ids])
    low_cols = {assay[k.split("_")[-1]]: i for i, k in enumerate(low_hdr)}
    assert set(low_cols) == set(columns) and set(low_raw) == set(raw)
    jl = [low_cols[norm(s)] for s in p.assays]
    low = np.array([[float(low_raw[k][j]) if low_raw[k][j] else np.nan for j in jl] for k in ids])
    legacy = probe.read_matrix(folder, p)
    diff = ~np.isclose(np.clip(np.nan_to_num(x) / 100, 0, 1), legacy, atol=1e-10, rtol=0)
    suspect = diff.any(axis=1)
    assert np.array(p.compounds)[suspect].tolist() == ["44571449"]
    assert ids[np.flatnonzero(suspect)[0]] == "CHEMBL475761"
    assert (legacy[np.isnan(x)] == 0).all()
    book = openpyxl.load_workbook(book_path, read_only=True, data_only=True)
    rows = list(book["PKIS HeatMap 1uM"].iter_rows(min_row=4, max_row=372, values_only=True))
    book.close()
    chemo = defaultdict(set)
    for r in rows:
        chemo[norm(r[0])].add(r[2])
    codes = [set.union(*(chemo[norm(name)] for name in names[k])) for k in ids]
    valid = np.array([len(c) == 1 for c in codes])
    print(
        "unresolved chemotype",
        sum(~valid),
        [names[k] for k, v in zip(ids, valid, strict=True) if not v][:8],
    )
    labels = np.array([next(iter(c)) if len(c) == 1 else "" for c in codes])
    j = p.assays.index("ERBB4")
    info = dict(
        sha_raw=RAW,
        sha_gz=GZ,
        sha_heatmap=BOOK,
        sha_low=LOW,
        low_missing=int(np.isnan(low).sum()),
        missing=int(np.isnan(x).sum()),
        missing_rows=int(np.isnan(x).any(axis=1).sum()),
        raw_negative=int((x < 0).sum()),
        raw_zero=int((x == 0).sum()),
        above100=int((x > 100).sum()),
        near90=int((np.abs(x - 90) <= 1).sum()),
        uncertain_rows=int(suspect.sum()),
        disagree_cells=int(diff.sum()),
        disagree_hits=int(((x >= 90) != p.hits).sum()),
        raw_erbb4=float(x[suspect, j][0]),
        processed_erbb4=float(legacy[suspect, j][0] * 100),
        chemotype_resolved=int(valid.sum()),
        chemotype_groups=len(set(labels[valid])),
    )
    (out / "source.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf8")
    return ~suspect, np.isfinite(x).all(axis=1), valid, labels, np.clip(low / 100, 0, 1)


def dose_study(key, p, a, low, mask, group):
    from kinasescout import benchmark, policies

    s = p.similarity
    labels = np.asarray(p.assays)
    found = defaultdict(list)
    gs = []
    eligible = 0
    for g in np.unique(group[mask]):
        tr = np.flatnonzero(mask & (group != g))
        tr = tr[np.argsort(np.array(p.compounds)[tr])]
        b = p.hits[tr]
        order = np.lexsort((labels, -b.mean(0)))
        o, c = order[:5], order[5:]
        h, low_train = a[tr], low[tr]
        projected = h / (10 - 9 * h)
        effective = np.where(np.isfinite(low_train), low_train, projected)
        targets = {
            "square_blend": h**2,
            "hill_control": (h**2 + projected) / 2,
            "dose_mix": (h**2 + effective) / 2,
            "consistency": h**2 * np.exp(-np.abs(effective - projected)),
        }
        for i in np.flatnonzero(mask & (group == g)):
            sim = s[i, tr]
            co = policies.rank(b, sim, {j: p.hits[i, j] for j in o}, list(c), p.assays, 5).scores[
                "cohit"
            ]
            gs.append(g)
            eligible += int(p.hits[i, c].any())
            for name, z in targets.items():
                score = (probe.near(sim, z) + co) / 2
                ids = c[np.lexsort((labels[c], -score[c]))][:5]
                found[name].append(int(p.hits[i, ids].any()))
    rows = []
    for k, v in found.items():
        d = np.subtract(v, found["square_blend"])
        dc = np.subtract(v, found["hill_control"])
        ci = np.array(benchmark.interval(d, np.asarray(gs))) * 100
        rows.append(
            dict(
                split=key,
                policy=k,
                n=len(v),
                eligible=eligible,
                success=sum(v),
                win=(d > 0).sum(),
                loss=(d < 0).sum(),
                diff_pp=round(d.mean() * 100, 3),
                lo=round(ci[0], 3),
                hi=round(ci[1], 3),
                win_vs_control=(dc > 0).sum(),
                loss_vs_control=(dc < 0).sum(),
            )
        )
    return rows


if __name__ == "__main__":
    from sensitivity import study

    root = Path("data/raw")
    folder = root / "informers-1.0.2/data"
    panel = reference.load(folder)
    out = Path("docs/v0.2/experiments/run")
    out.mkdir(parents=True, exist_ok=True)
    ok, complete, mapped, chemotypes, low = align(
        panel, folder, next((root / "PKIS").glob("3. PKIS*.xlsx")), out
    )
    a = probe.read_matrix(folder, panel)
    s = panel.similarity
    all_groups = probe.policies.components(s, 0.6)
    data = []
    doses = []
    for key, mask, group in [
        ("exclude_conflict", ok, all_groups),
        ("complete_case", ok & complete, all_groups),
        ("chemotype", ok & complete & mapped, chemotypes),
    ]:
        data += study(key, panel, a, group, s, mask)
        if key != "exclude_conflict":
            doses += dose_study(key, panel, a, low, mask, group)
    probe.save_csv(out, "source_sensitivity.csv", data)
    probe.save_csv(out, "dose.csv", doses)
