"""Explicit, restricted KLIFS accession lookups and reviewed structure imports."""

import csv
import json
import re
import time
from collections import defaultdict
from datetime import UTC, datetime
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen

from ..pockets import AA
from ..reference import digest
from .inputs import read_table, receipt, require, save, sha, table, verify

INITIAL = {"KIT", "PLK1", "CLK2", "Aurora.C", "ERBB4", "PYK2"}
FIELDS = "assay_id gene_symbol taxon uniprot isoform domain_start domain_end construct mutations partners family klifs_id pdb_id chain mapping_status evidence_url release reviewer pocket residues resolution dfg alpha_c ligand_check".split()
API = "https://klifs.net/api/kinase_ID?kinase_name="


def klifs(ids, cache, network):
    rows = []
    sources = []
    for start in range(0, len(ids), 25):
        group = ids[start : start + 25]
        url = API + ",".join(group) + "&species=Human"
        path = cache / (digest(url.encode()) + ".json")
        if not path.exists() and network:
            cache.mkdir(parents=True, exist_ok=True)
            for i in range(3):
                try:
                    with urlopen(url, timeout=15) as response:
                        data = response.read(1_000_000)
                    records = json.loads(data)
                    require(isinstance(records, list), "KLIFS response invalid")
                    save(
                        path,
                        dict(
                            url=url,
                            version="KLIFS API 0.3",
                            terms="https://klifs.net/ | local research only, review before redistribution",
                            utc=datetime.now(UTC).isoformat(),
                            sha256=digest(data),
                            payload=data.decode(),
                        ),
                    )
                    break
                except HTTPError as e:
                    if e.code == 429 and i < 2:
                        time.sleep(2**i)
                    else:
                        break
                except (OSError, ValueError):
                    break
        if not path.exists():
            sources.append(dict(url=url, status="unavailable"))
            continue
        item = json.loads(path.read_bytes())
        body = item.pop("payload")
        require(
            item["url"] == url and digest(body.encode()) == item["sha256"], "Target cache mismatch"
        )
        sources.append(item)
        rows.extend(
            x for x in json.loads(body) if x["uniprot"] in group and x["species"] == "Human"
        )
    return rows, sources


def coverage(row):
    return sum(c in AA for c in row["pocket"])


def reviewed(path, assays):
    import math

    choices = defaultdict(list)
    for r in read_table(path):
        require(
            set(FIELDS) <= r.keys()
            and r["assay_id"] in assays
            and r["mapping_status"] in {"verified", "ambiguous", "missing", "excluded"},
            "Invalid reviewed mapping",
        )
        if r["mapping_status"] != "verified" or r["ligand_check"] not in {
            "no_ligand",
            "excluded_all_pkis1",
        }:
            continue
        require(
            all(r[k].strip() for k in FIELDS[:18])
            and r["taxon"] == "9606"
            and r["uniprot"] == assays[r["assay_id"]].get("uniprot")
            and r["evidence_url"].startswith("https://"),
            "Missing construct evidence",
        )
        require(
            r["domain_start"].isdigit()
            and r["domain_end"].isdigit()
            and 0 < int(r["domain_start"]) <= int(r["domain_end"])
            and re.fullmatch("[A-Za-z0-9]{4}", r["pdb_id"]),
            "Invalid domain or PDB ID",
        )
        if not re.fullmatch(r"[A-Za-z0-9-]+", r["family"]) or coverage(r) < 68:
            continue
        numbers = r["residues"].split(",")
        require(
            len(numbers) == len(r["pocket"]) == 85
            and len(set(numbers) - {"-"}) == coverage(r)
            and all(
                (bool(re.fullmatch(r"-?\d+[A-Za-z]?", v)) if a in AA else v == "-")
                for a, v in zip(r["pocket"], numbers, strict=True)
            ),
            "Invalid residue mapping",
        )
        if r["resolution"]:
            require(
                math.isfinite(float(r["resolution"])) and float(r["resolution"]) > 0,
                "Invalid resolution",
            )
        choices[r["assay_id"]].append(r)
    result = {}
    for name, group in choices.items():
        if (
            len(
                {
                    (
                        r["uniprot"],
                        r["isoform"],
                        r["construct"],
                        r["mutations"],
                        r["partners"],
                        r["family"],
                    )
                    for r in group
                }
            )
            == 1
        ):
            result[name] = min(
                group,
                key=lambda r: (
                    -coverage(r),
                    float(r["resolution"] or "inf"),
                    r["pdb_id"],
                    r["chain"],
                ),
            )
    return result


def prepare(audit, out, cache=None, ids=None, network=False, mapping=None):
    a = verify(audit)
    permitted = set((audit / "public_ids.txt").read_text().split())
    approved = sorted(set(ids.read_text().split())) if ids else []
    require(
        (not network or approved)
        and set(approved) <= permitted
        and all(re.fullmatch("[A-Z0-9]{6,10}", x) for x in approved),
        "Supply only public IDs from the audit",
    )
    require(not out.exists(), "Output directory already exists")
    records, sources = klifs(approved, cache, network) if cache else ([], [])
    require(not network or cache, "Specify --cache for network retrieval")
    by_id = defaultdict(list)
    for r in records:
        by_id[r["uniprot"]].append(r)
    strict = reviewed(mapping, a["assays"]) if mapping else {}
    hints = {}
    chains = defaultdict(list)
    for name in ("kinase_metadata_converted.csv", "kinconfbench_allpdb_summary.csv"):
        meta = a["external"].get(name, {})
        if meta.get("status") != "audited":
            continue
        path = Path(a["root"]) / meta["path"]
        require(sha(path) == meta["sha256"], "Source changed")
        with path.open(encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                if "UniprotID" in r:
                    hints[r["UniprotID"]] = r
                elif r["organism"] == "Homo sapiens" and r["num_mutations"] == "0":
                    chains[r["canonical_uniprot"]].append(r["structure_chain"])
    rows = []
    for key in a["order"]:
        meta = a["assays"][key]
        acc = meta.get("uniprot", "")
        row = dict.fromkeys(FIELDS, "")
        row.update(
            assay_id=key,
            uniprot=acc,
            taxon="9606" if meta.get("species") == "Homo sapiens" else "",
            mapping_status="ambiguous" if acc else "missing",
            reviewer="pending",
            evidence_url="https://www.ebi.ac.uk/chembl/explore/assay/" + meta.get("chembl", ""),
        )
        matches = by_id[acc]
        if len(matches) == 1 and "variant" not in meta.get("description", "") and row["taxon"]:
            r = matches[0]
            row.update(
                klifs_id=r["kinase_ID"],
                pocket=r["pocket"] or "",
                family=r["family"] or "",
                gene_symbol=r["HGNC"],
                release="KLIFS API 0.3",
            )
        if key in strict:
            row.update({k: strict[key][k] for k in FIELDS})
        row.update(
            initial=int(key in INITIAL),
            missing_positions=85 - coverage(row),
            mask="".join("1" if c in AA else "0" for c in row["pocket"]),
            huksa_gene=hints.get(acc, {}).get("HGNCName", ""),
            candidate_chains=",".join(sorted(chains[acc])),
            description=meta.get("description", ""),
        )
        rows.append(row)
    out.mkdir(parents=True)
    table(out / "mapping.tsv", rows)
    return receipt(
        out,
        dict(
            audit=sha(audit / "manifest.json"),
            sources=sources,
            verified=len(strict),
            mapping_source=sha(mapping) if mapping else None,
            proxy=sum(usable(r, True) for r in rows),
        ),
        ["mapping.tsv"],
    )


def usable(r, proxy):
    return bool(
        (r["mapping_status"] == "verified" or (proxy and r["mapping_status"] == "ambiguous"))
        and r["family"]
        and len(r["pocket"]) == 85
        and coverage(r) >= 68
    )
