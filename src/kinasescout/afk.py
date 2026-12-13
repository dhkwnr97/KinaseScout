"""Read-only AlphaFold Kinome intersections after recommendations have been frozen."""

import csv
import json
import math
import re
from html import escape
from urllib.parse import urlsplit

from .evaluate import frozen_run
from .reference import digest

SITE = "taxon substrate_accession isoform sequence_sha256 residue position_1based".split()
PAIR = "kinase_accession kinase_isoform rank pair_score site_trust list_scope source_url release license".split()
MAP = "assay_id taxon kinase_accession kinase_isoform mapping_status evidence_url".split()
NOTICE = "Predicted kinase–substrate context only. Compound binding and changes in cellular phosphorylation are untested. AlphaFold Kinome data are for noncommercial use under CC BY-NC 4.0."


def read_rows(path, fields, checksums):
    if path is None:
        return []
    data = path.read_bytes()
    checksums[path.name] = digest(data)
    reader = csv.DictReader(data.decode("utf-8-sig").splitlines(), strict=True)
    header = reader.fieldnames or []
    if len(header) != len(set(header)) or not set(fields) <= set(header):
        raise ValueError(f"Required fields in {path.name}: {fields}")
    rows = []
    for row in reader:
        if None in row or None in row.values():
            raise ValueError("Malformed annotation")
        rows.append({k: v.strip() for k, v in row.items()})
    return rows


def source(url):
    parts = urlsplit(url)
    return parts.scheme == "https" and bool(parts.hostname)


def sourced(r):
    return (
        source(r["source_url"])
        and r["release"]
        and r["license"] in {"CC BY-NC 4.0", "CC-BY-NC-4.0"}
        and r["list_scope"] in {"top_k", "complete"}
    )


def numeric(r):
    result = {k: r[k] or None for k in PAIR}
    for k in ["rank", "site_trust", "pair_score"]:
        if r[k]:
            value = int(r[k]) if k == "rank" else float(r[k])
            if not math.isfinite(value) or (k == "rank" and value < 1):
                raise ValueError("Invalid rank or score")
            result[k] = value
    return result


def classify(site, assay, links, annotations):
    if site["residue"] == "Y":
        return "unsupported", {}
    seq = site.get("sequence", "").upper()
    pos = site["position_1based"]
    if (
        not all(site[k] for k in SITE)
        or not pos.isdecimal()
        or int(pos) < 1
        or site["residue"] not in ("S", "T")
        or not re.fullmatch("[a-f0-9]{64}", site["sequence_sha256"])
        or not seq
        or digest(seq.encode()) != site["sequence_sha256"]
        or int(pos) > len(seq)
        or seq[int(pos) - 1] != site["residue"]
    ):
        return "ambiguous", {}
    if not annotations:
        return "missing_source", {}
    mappings = [r for r in links if r["assay_id"] == assay]
    if len(mappings) != 1:
        return "ambiguous", {}
    m = mappings[0]
    if (
        m["mapping_status"] != "verified"
        or not source(m["evidence_url"])
        or m["taxon"] != site["taxon"]
        or not m["kinase_accession"]
        or not m["kinase_isoform"]
    ):
        return "ambiguous", {}
    nearby = [
        r
        for r in annotations
        if r["substrate_accession"] == site["substrate_accession"] and r["position_1based"] == pos
    ]
    if not nearby:
        return "missing_source", {}
    exact = [r for r in nearby if all(r[k] == site[k] for k in SITE)]
    if not exact:
        return "ambiguous", {}
    if not all(sourced(r) for r in exact):
        return "missing_source", {}
    provenance = {(r["source_url"], r["release"], r["list_scope"], r["site_trust"]) for r in exact}
    if len(provenance) != 1 or any(
        not r["kinase_accession"] or not r["kinase_isoform"] for r in exact
    ):
        return "ambiguous", {}
    rows = [r for r in exact if r["kinase_accession"] == m["kinase_accession"]]
    common = {k: exact[0][k] for k in ("source_url", "release", "list_scope", "license")}
    common.update(
        mapping_source=m["evidence_url"],
        kinase_accession=m["kinase_accession"],
        kinase_isoform=m["kinase_isoform"],
    )
    if not rows:
        return "not_listed", common
    selected = [r for r in rows if r["kinase_isoform"] == m["kinase_isoform"]]
    if len({tuple(r[k] for k in PAIR) for r in selected}) != 1:
        return "ambiguous", common
    return "matched", {**common, **numeric(selected[0])}


def explain(run, sites, afk, out, mapping=None):
    if out.resolve().is_relative_to(run.resolve()):
        raise ValueError("Use a separate output directory")
    result = frozen_run(run)
    hashes = {}
    queries = read_rows(sites, SITE, hashes)
    links = read_rows(mapping, MAP, hashes) if queries else []
    annotations = read_rows(afk, SITE + PAIR, hashes) if queries else []
    rows = []
    for site in queries:
        for assay in result["selected"][result["default_policy"]]:
            state, detail = classify(site, assay, links, annotations)
            rows.append(
                dict(assay_id=assay, site={k: site[k] for k in SITE}, status=state, **detail)
            )
    payload = dict(
        run_id=result["run_id"],
        ranking_sha256=result["files"]["ranking.csv"],
        inputs=hashes,
        status="not_requested" if not queries else "completed",
        results=rows,
        notice=NOTICE,
    )
    out.mkdir(parents=True)
    (out / "explanation.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False), encoding="utf8"
    )
    html = [
        '<!doctype html><meta charset="utf-8"><title>KinaseScout · AFK</title><h1>Phosphosite evidence</h1>',
        f"<p>{NOTICE}</p><p>Run {escape(payload['run_id'])} · {payload['status']}</p>",
        "<p>Absence from a top-k list is not a negative measurement.</p>",
    ]
    for row in rows:
        s = row["site"]
        label = f"{row['assay_id']} · {s['substrate_accession']} {s['residue']}{s['position_1based']} · {row['status']}"
        html.append(f"<h2>{escape(label)}</h2>")
        html.extend(
            f"<p>{escape(k)} · {escape(str(v))}</p>"
            for k, v in row.items()
            if k not in {"assay_id", "site", "status"} and v is not None
        )
    (out / "report.html").write_text("\n".join(html), encoding="utf8")
    return payload
