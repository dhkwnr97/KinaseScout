"""Exploratory public structure proxies. Never change the approved atlas."""

import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

from kinasescout.research.inputs import require, sha


def screen(atlas, mapping):
    directory = atlas.parent / "klifs-screen"
    urls = (directory / "urls.txt").read_text().splitlines()
    pool = defaultdict(list)
    hashes = {}
    requested = []
    for i, url in enumerate(urls):
        path = directory / f"{20 * i}.json"
        ids = url.split("=")[-1].split(",")
        requested.extend(ids)
        hashes[url] = sha(path)
        for t in json.loads(path.read_bytes()):
            key = str(t["kinase_ID"])
            require(key in ids and t["species"] == "Human", "Unexpected structure")
            pool[key, t["pocket"]].append(t)
    require(set(requested) == {r["klifs_id"] for r in mapping if r["pocket"]}, "Incomplete query")
    records = []
    for r in mapping:
        seq = r["pocket"]
        matches = (
            pool[r["klifs_id"], seq] if re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]{85}", seq) else []
        )
        best = min(matches, key=lambda t: t["structure_ID"]) if matches else {}
        records.append(
            dict(
                assay=r["assay_id"],
                family=r["family"],
                sequence=seq if best else "",
                count=len(matches),
                pdb=best.get("pdb", ""),
                chain=best.get("chain", ""),
                structure=best.get("structure_ID", ""),
            )
        )
    return records, hashes


def shuffle(records):
    rng = np.random.default_rng(50601)
    groups = defaultdict(list)
    result = [dict(r) for r in records]
    for i, r in enumerate(records):
        if r["sequence"] and r["family"]:
            groups[r["family"]].append(i)
    for indices in groups.values():
        for i, j in zip(indices, rng.permutation(indices), strict=True):
            result[i]["sequence"] = records[j]["sequence"]
    return result


def terms(records, j, picks):
    anchor = records[j]["sequence"]
    seqs = [records[k]["sequence"] for k in picks if anchor and records[k]["sequence"]]
    scores = [sum(a == b for a, b in zip(anchor, s, strict=True)) / 85 for s in seqs]
    return len(scores) / 5, max(scores, default=0)


def grades(root):
    atlas = root / "akt-pilot"
    folder = root / "construct44"
    with (atlas / "assay_map.csv").open() as f:
        mapping = list(csv.DictReader(f))
    records, hashes = screen(atlas, mapping)
    index = {r["assay"]: r for r in records}
    with (folder / "audit.csv").open(encoding="utf8") as f:
        queue = list(csv.DictReader(f))
    require(len({r["assay_id"] for r in queue}) == len(queue) == 44, "Queue drift")
    cert = json.loads((folder / "manual/akt2_evidence.json").read_bytes())
    lots = cert["certificates"]
    require(
        cert["matched"] == 481
        and cert["reference"] == "P31751"
        and len({r["lot"] for r in lots}) == 6
        and len({r["sequence_sha256"] for r in lots}) == 1
        and all(sha(folder / "manual" / r["file"]) == r["sha256"] for r in lots),
        "Certificate drift",
    )
    output = []
    for r in queue:
        name = r["assay_id"]
        item = index[name]
        seq = item["sequence"]
        canonical = json.loads((folder / (r["uniprot"] + ".json")).read_bytes())["sequence"][
            "value"
        ]
        require(
            not seq or re.search(".*?".join(seq), canonical), "Pocket outside canonical sequence"
        )
        require(
            r["eligible"] == "False" and r["exact_lot_construct"] == "unverified",
            "Reassess grade A",
        )
        grade = "B" if name == "AKT2" else "C" if seq else "D"
        output.append(
            dict(
                assay=name,
                grade=grade,
                uniprot=r["uniprot"],
                catalog=r["catalog"],
                lot=r["lot"],
                matches=item["count"],
                pdb=item["pdb"],
                chain=item["chain"],
                klifs_structure=item["structure"],
                limitation=r["prior_reason"],
                eligible=False,
            )
        )
    with Path(__file__).with_name("construct_grades.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=output[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(output)
    (root / "klifs-screen" / "manifest.json").write_text(
        json.dumps(dict(hashes=hashes, records=records), indent=2)
    )


if __name__ == "__main__":
    grades(Path("runs/v0.5/02"))
