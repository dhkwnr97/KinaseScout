"""Read-only source inventory. No independent panel outcomes, deserialization or extraction."""

import csv
import gzip
import hashlib
import math
import tarfile
from collections import Counter

from .inputs import pinned, require, sha


def metadata(book):
    drugs = [
        r[0]
        for r in book["Table S1"].iter_rows(min_row=13, max_row=104, max_col=1, values_only=True)
        if r[0]
    ]
    targets = sum(
        bool(r[1] and r[2])
        for r in book["Table S2"].iter_rows(min_row=26, max_col=10, values_only=True)
    )
    header = next(book["Table S4"].iter_rows(min_row=9, max_row=9, values_only=True))
    return dict(
        drugs=len(set(drugs)),
        name_hashes=sorted(hashlib.sha256(s.encode()).hexdigest() for s in drugs),
        targets=targets,
        header_nonempty=sum(bool(i) for i in header),
        outcomes="sealed",
        structures=0,
        reason="S1 contains names only. No verified 92-drug structure crosswalk.",
    )


def archive(path):
    allowed = {"README.md", "LICENSE", "SHA256SUMS.txt"} | {
        f"kinase_splits/kinase_human/{s}.csv" for s in ["train", "val", "test"]
    }
    sums = {}
    seen = {}
    labels = {}
    with tarfile.open(path, "r|gz") as tar:
        for member in tar:
            name = member.name.removeprefix("dataset_clean/")
            if not member.isfile() or member.name != "dataset_clean/" + name or name not in allowed:
                continue
            require(name not in seen and member.size < 350_000_000, "Unexpected DT member")
            f = tar.extractfile(member)
            h = hashlib.sha256()
            if name.endswith(".csv"):

                def lines(stream, hasher):
                    for b in stream:
                        hasher.update(b)
                        yield b.decode("utf8")

                reader = csv.reader(lines(f, h))
                require(
                    next(reader) == ["", "SMILES", "Target Sequence", "Label"],
                    "Unexpected DT header",
                )
                counts = Counter(
                    r[3] if len(r) == 4 and r[1] and r[2] and r[3] in ("0", "1") else "invalid"
                    for r in reader
                )
                labels[name] = dict(counts)
            else:
                content = f.read()
                h.update(content)
                if name == "SHA256SUMS.txt":
                    for line in content.decode().splitlines():
                        value, k = line.split(maxsplit=1)
                        sums[k.removeprefix("./")] = value
            seen[name] = h.hexdigest()
    require(
        set(seen) == allowed
        and all(sums.get(k) == v for k, v in seen.items() if k != "SHA256SUMS.txt"),
        "DT checksums failed",
    )
    return dict(
        sha256_internal=seen,
        labels=labels,
        license="CC-BY-SA-4.0",
        training_rows=0,
        reason="No pChEMBL or shared_scaffold fields in human splits. Test reserved.",
    )


def quantitative(row):
    flags = ["type_IC50", "type_KD", "type_Ki"]
    if (
        row["relation"] != "="
        or row["Protein_Type"] != "WT"
        or row["target_id"] != row["accession"] + "_WT"
    ):
        return False
    if (
        row["type_other"] != "0"
        or row["type_EC50"] != "0"
        or sorted(row[k] for k in flags) != ["0", "0", "1"]
    ):
        return False
    try:
        return math.isfinite(float(row["pchembl_value_Median"]))
    except ValueError:
        return False


def profile(root, docs):
    import openpyxl

    inventory = pinned(
        docs / "local_inputs.tsv",
        "bab2a4bca2dca54503462b6924d9ad9f365e9de314e4f26ae4220f1e40501312",
    )
    results = {}
    activity = {}
    for spec in inventory:
        path = root / spec["path"]
        info = results[path.name] = dict(
            path=spec["path"], training_rows=0, terms="audit only, redistribution unverified"
        )
        try:
            info["sha256"] = sha(path)
            require(info["sha256"] == spec["sha256"], "Checksum mismatch")
            if path.name.endswith(".tar.gz"):
                info.update(archive(path))
            else:
                rows = 0
                keys = set()
                targets = set()
                counts = Counter()
                opener = gzip.open if path.suffix == ".gz" else open
                with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
                    reader = csv.DictReader(f)
                    require(len(reader.fieldnames) == int(spec["columns"]), "Column count mismatch")
                    for r in reader:
                        rows += 1
                        if "Activity_ID" in r:
                            keys.add(r["Activity_ID"])
                            targets.add(r["target_id"])
                            if quantitative(r):
                                counts["WT_single_endpoint_equal"] += 1
                                if all(
                                    r[k] and ";" not in r[k]
                                    for k in ("source", "AID", "doc_id", "all_doc_ids")
                                ):
                                    counts["single_provenance_candidates"] += 1
                        elif "variant_id" in r:
                            counts["no_doi"] += int(not r["doi"])
                            counts["variant"] += int(bool(r["variant_id"]))
                        elif "structure_chain" in r:
                            keys.add(r["structure_chain"])
                            counts["human_no_reported_mutations"] += int(
                                r["organism"] == "Homo sapiens" and r["num_mutations"] == "0"
                            )
                        elif "pActivity" in path.name:
                            counts["blank_cells"] += sum(v == "" for v in r.values())
                require(rows == int(spec["records"]), "Row count mismatch")
                info.update(rows=rows, counts=dict(counts))
                if targets:
                    activity[path.name] = keys
                    info.update(
                        target_ids=len(targets),
                        unique_activities=len(keys),
                        origin="Papyrus 05.6, doi:10.1021/acs.jcim.3c00132",
                    )
                if "allpdb" in path.name:
                    info.update(unique_chains=len(keys), cifs=len(list(path.parent.rglob("*.cif"))))
            info["status"] = "audited"
        except (OSError, ValueError, KeyError, tarfile.TarError, csv.Error) as e:
            info.update(status="blocked", reason=str(e))
    if len(activity) == 2:
        results["activity_id_intersection"] = len(set.intersection(*activity.values()))
    try:
        path = root / "data/raw/KiRHub/41587_2026_3090_MOESM4_ESM.xlsx"
        book = openpyxl.load_workbook(path, read_only=True, data_only=True)
        try:
            results["kirhub"] = metadata(book)
        finally:
            book.close()
    except (OSError, KeyError, ValueError, StopIteration) as e:
        results["kirhub"] = dict(outcomes="sealed", reason=str(e))
    return results
