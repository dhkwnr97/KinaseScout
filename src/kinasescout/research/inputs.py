"""Pinned, one-to-one reconstruction of the PKIS1 development population."""

import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

from .. import reference
from ..case import _unique

REF = "data/raw/informers-1.0.2/data"
SOURCE = REF + "/original_data/pkis1/"
FILES = {
    SOURCE
    + "pkis1_1uM_raw.csv": "d708ed8330bc20426e0a28f1e5b61b4bddc77180aceab263fdc333fb0f97337a",
    SOURCE
    + "PKIS_screening_data.csv.gz": "81d7f9f82f7ee8e6b0f38dafe523da7254aaabe9449758a056372511d7868ad0",
    "data/raw/PKIS/3. PKIS Nanosyn Assay Heatmaps.xlsx": "b3da1e71367f36f1baa9f78bc7a3d88b7a1e3df65bc707877c0e02ca84c007c3",
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def token(obj):
    return reference.digest(json.dumps(obj, sort_keys=True, allow_nan=False).encode())


def protocol(path):
    obj = json.loads(path.read_bytes(), object_pairs_hook=_unique)
    # No implicit override of locked comparisons, gates, numeric types or seals.
    require(
        token(obj) == "b514cd733bddadd378459685d74559facbc0c81cb867ba4b501f8d2e2599be4c",
        "Expected the exact v0.3.1 protocol. New designs require a new version.",
    )
    return obj


def save(path, obj):
    path.write_text(
        json.dumps(obj, allow_nan=False, indent=2, sort_keys=True) + "\n", encoding="utf8"
    )


def table(path, rows, fields=None):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(
            f, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t", strict=True))


def pinned(path, expected):
    require(
        reference.digest(path.read_bytes().replace(b"\r\n", b"\n")) == expected,
        f"Unexpected table: {path}",
    )
    return read_table(path)


def receipt(out, info, files):
    info["files"] = {name: sha(out / name) for name in files}
    save(out / "manifest.json", info)
    (out / "manifest.sha256").write_text(sha(out / "manifest.json"))
    return info


def verify(folder):
    require(
        sha(folder / "manifest.json") == (folder / "manifest.sha256").read_text(),
        "Manifest checksum mismatch",
    )
    data = json.loads((folder / "manifest.json").read_bytes())
    for name, value in data["files"].items():
        file = folder / name
        require(
            file.resolve().parent == folder.resolve() and sha(file) == value,
            "Artifact checksum mismatch",
        )
    return data


def norm(s):
    return re.sub("[^a-z0-9]", "", s.lower())


def align(root, p):
    import openpyxl
    from rdkit import Chem, rdBase

    paths = [root / k for k in FILES]
    for path, expected in zip(paths, FILES.values(), strict=True):
        require(sha(path) == expected, f"Checksum mismatch {path.name}")
    with paths[0].open(encoding="utf-8-sig") as f:
        rows = csv.reader(f)
        header = next(rows)[1:]
        raw = _unique((r[0], r[1:]) for r in rows)
    names = defaultdict(set)
    smiles = {}
    assays = {}
    with gzip.open(paths[1], "rt", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            label = row["ASSAY"]
            if "Nanosyn" not in label or not re.search(r" (0\.1|1) uM", label):
                continue
            key = row["CHEMBL_ID"]
            names[key].add(row["COMPOUND_NAME"])
            smiles[key] = row["SMILES"]
            assays[row["ASSAY_CHEMBL_ID"]] = [label, row["UNIPROT_ID"], row["SPECIES"]]
    columns = {}
    for i, h in enumerate(header):
        aid = h.rsplit("_", 1)[-1]
        label, acc, species = assays[aid]
        k = norm(
            label.split(" mean inhibition")[0]
            .replace(" mutant", "")
            .replace(" (splice variant)", "")
        )
        columns[k] = (i, dict(chembl=aid, description=label, uniprot=acc, species=species))
    selected = [columns[norm(a)] for a in p.assays]
    require(len(columns) == 224 and len({j for j, _ in selected}) == 192, "Assay alignment failed")

    def key_of(s):
        return Chem.MolToInchiKey(Chem.MolFromSmiles(s))

    with rdBase.BlockLogs():
        reverse = _unique((key_of(s), k) for k, s in smiles.items())
        special = {"70682205": "CHEMBL1909346", "70696859": "CHEMBL1909348"}
        for i, k in special.items():
            require(key_of(p.structures[i])[:14] == key_of(smiles[k])[:14], "Connectivity mismatch")
        ids = [
            special[i] if i in special else reverse[key_of(p.structures[i])] for i in p.compounds
        ]
    require(
        len(reverse) == len(set(ids)) == 366 and set(raw) == set(ids), "Compound alignment failed"
    )
    x = np.array([[float(raw[k][j]) if raw[k][j] else np.nan for j, _ in selected] for k in ids])
    conflict = ~np.isclose(np.clip(np.nan_to_num(x) / 100, 0, 1), p.activity, rtol=0, atol=1e-10)
    require(
        np.array(p.compounds)[conflict.any(1)].tolist() == ["44571449"]
        and ids[p.compounds.index("44571449")] == "CHEMBL475761",
        "Unexpected conflict",
    )
    book = openpyxl.load_workbook(paths[2], read_only=True, data_only=True)
    groups = defaultdict(set)
    try:
        for name, _, g in book["PKIS HeatMap 1uM"].iter_rows(
            min_row=4, max_row=372, max_col=3, values_only=True
        ):
            groups[norm(name)].add(g)
    finally:
        book.close()
    clean = {}
    excluded = []
    for i, k in enumerate(ids):
        gs = set().union(*(groups[norm(name)] for name in names[k]))
        require(len(gs) == 1 and None not in gs, f"Ambiguous chemotype {k}")
        bad = np.isnan(x[i]) | conflict[i]
        if bad.any():
            excluded.append(
                dict(
                    compound=p.compounds[i],
                    chembl=k,
                    reason="missing" if np.isnan(x[i]).any() else "conflict",
                    assays=",".join(np.array(p.assays)[bad]),
                )
            )
        else:
            clean[p.compounds[i]] = str(gs.pop())
    require(
        len(clean) == 323 and len(set(clean.values())) == 31 and np.isnan(x).sum() == 44,
        "Unexpected sample",
    )
    return (
        dict(status="ready", n=len(clean), missing=44, groups=clean, source=FILES),
        {a: m for a, (_, m) in zip(p.assays, selected, strict=True)},
        excluded,
    )


def audit(root: Path, config: Path, out: Path, external=True):
    settings = protocol(config)
    p = reference.load(root / REF)
    out.mkdir(parents=True)
    save(out / "protocol.json", settings)
    try:
        require(p.structures is not None, "Missing pinned PKIS1 structures")
        primary, assays, excluded = align(root, p)
    except (ValueError, KeyError, OSError, ImportError) as e:
        primary, assays, excluded = (
            dict(status="blocked", reason=str(e), n=None),
            dict.fromkeys(p.assays, {}),
            [],
        )
    table(out / "exclusions.tsv", excluded, ["compound", "chembl", "reason", "assays"])
    ids = sorted(
        {
            a["uniprot"]
            for a in assays.values()
            if a.get("species") == "Homo sapiens" and re.fullmatch("[A-Z0-9]{6,10}", a["uniprot"])
        }
    )
    (out / "public_ids.txt").write_text("\n".join(ids) + "\n")
    extra = {}
    if external:
        from .external import profile

        try:
            extra = profile(root, config.parent)
        except (OSError, ValueError, ImportError) as e:
            extra = dict(inventory=dict(status="blocked", reason=str(e)))
    return receipt(
        out,
        dict(
            root=str(root.resolve()),
            reference=p.hashes,
            primary=primary,
            assays=assays,
            order=p.assays,
            external=extra,
        ),
        ["protocol.json", "exclusions.tsv", "public_ids.txt"],
    )
