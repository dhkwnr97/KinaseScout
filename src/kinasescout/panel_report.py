"""Compare independent D0 assay rankings and attach exact-structure evidence."""

import argparse
import csv
import json
import math
from collections import Counter
from html import escape
from pathlib import Path

from .chemistry import audit_structure
from .multipanel import digest, load


def complete_columns(labels, rows):
    if not rows or len(set(labels)) != len(labels) or any(len(r) != len(labels) for r in rows):
        raise ValueError("Ambiguous or empty panel.")
    missing = {}
    kept = []
    for j, name in enumerate(labels):
        count = 0
        for row in rows:
            v = row[j]
            if v in (None, "", "NA"):
                count += 1
            elif not 0 <= float(v) <= 100:
                raise ValueError(f"Invalid percent in {name}")
        if count:
            missing[name] = count
        else:
            kept.append(j)
    return kept, missing


def compare(panels, smiles, budget=5, evidence=None):
    q = audit_structure(smiles)
    if not panels or len({(p.meta["panel_id"], p.meta["version"]) for p in panels}) != len(panels):
        raise ValueError("Use distinct panel identifiers and versions.")
    results = []
    labels = Counter()
    for p in panels:
        result = p.score(smiles, budget)
        result["assay_count"] = len(p.assays)
        result["manifest_sha256"] = getattr(p, "manifest_sha256", None)
        results.append(result)
        labels.update(r["assay"] for r in result["ranking"])
    return dict(
        query=q["full_key"],
        budget=budget,
        panels=results,
        shared_labels=sorted(k for k, n in labels.items() if n > 1),
        evidence=(evidence or {}).get(q["full_key"], []),
    )


def safe_cell(v):
    if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@")):
        return "'" + v
    return v


def write_report(report, dest):
    """Keep user input as escaped text in HTML and inert text in spreadsheet exports."""
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False), encoding="utf8"
    )
    html = [
        """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>KinaseScout | Panel comparison</title>
<style>body{font:16px/1.55 system-ui;color:#17323c;background:#f2f6f8;max-width:990px;margin:auto;padding:3%}
section{background:white;border:1px solid #dae3e8;border-radius:14px;padding:20px;margin:20px 0;overflow:auto}
h1,h2{line-height:1.15}h2{color:#056a68}table{width:100%;border-collapse:collapse}
th,td{padding:9px;text-align:right;border-bottom:1px solid #dae3e8;font-variant-numeric:tabular-nums}
th:nth-child(2),td:nth-child(2){text-align:left}small{color:#405c64}strong{color:#006c64}
@media print{section{break-inside:avoid}}</style><body>
<strong>KINASESCOUT / 0.6 PREVIEW</strong><h1>Independent assay rankings</h1>""",
        f"<p>{escape(report['query'])} · Top {report['budget']} per panel</p>",
        "<p>Scores rank assays within one protocol. Do not average them or interpret them as probabilities. The total assay budget may exceed the per-panel limit.</p>",
        "<section><h2>Repeated labels</h2>"
        + escape(", ".join(report["shared_labels"]) or "None")
        + "<p>Exact label matches across two or more lists do not establish equivalent constructs or independent replication.</p></section>",
    ]
    with (dest / "ranking.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "panel",
                "version",
                "endpoint",
                "dose_uM",
                "rank",
                "assay",
                "score",
                "chemical",
                "prevalence",
            ]
        )
        for r in report["panels"]:
            m = r["protocol"]
            ident = m["panel_id"]
            html.extend(
                [
                    f"<section><h2>{escape(ident)}</h2>",
                    f"<strong>{escape(m['endpoint'])} · {m['concentration_uM']} µM</strong> · {escape(m['readout'])} · response {escape(m['comparator'])} {m['cutoff']}%",
                    f"<p>{r['training']} training compounds · {r['assay_count']} assays · {len(r['excluded'])} query exclusions · maximum similarity {r['neighbors'][0]['similarity']:.3f}</p>",
                    "<p>" + escape(r.get("scope", "")) + "</p>",
                    *(
                        "<p>"
                        + escape(item["summary"])
                        + " Evidence only. Scores are unchanged.</p>"
                        for item in r.get("construct_evidence", {}).values()
                    ),
                    "<table><tr><th>Rank</th><th>Assay</th><th>Score</th><th>Chemical</th><th>Prevalence</th></tr>",
                ]
            )
            for rank, item in enumerate(r["ranking"], 1):
                scores = [item[k] for k in ("score", "chemical", "prevalence")]
                if not all(map(math.isfinite, scores)):
                    raise ValueError("Nonfinite score.")
                w.writerow(
                    map(
                        safe_cell,
                        [
                            ident,
                            m["version"],
                            m["endpoint"],
                            m["concentration_uM"],
                            rank,
                            item["assay"],
                            *scores,
                        ],
                    )
                )
                html.append(
                    f"<tr><td>{rank}</td><td>{escape(item['assay'])}</td>"
                    + "".join(f"<td>{s:.5f}</td>" for s in scores)
                    + "</tr>"
                )
            html.append(
                "</table><p>Neighbors: "
                + escape(", ".join(n["compound"] for n in r["neighbors"]))
                + "</p><small>"
                + escape(m["source"])
                + "</small></section>"
            )
    html.append(
        "<section><h2>Exact structure evidence</h2><p>Annotations do not change the rankings. Missing evidence does not imply inactivity.</p>"
    )
    for row in report["evidence"]:
        html.append(
            "<p><strong>" + escape(row["source"]) + "</strong> " + escape(row["text"]) + "</p>"
        )
    if not report["evidence"]:
        html.append("<p>No linked evidence supplied for this full InChIKey.</p>")
    html.append("</section></body></html>")
    (dest / "report.html").write_text("\n".join(html), encoding="utf8")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folders", nargs="+", type=Path)
    cli.add_argument("--smiles", required=True)
    cli.add_argument("--budget", type=int, default=5)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--evidence", type=Path)
    args = cli.parse_args()
    panels = [load(f) for f in args.folders]
    data = args.evidence.read_bytes() if args.evidence else None
    report = compare(
        panels, args.smiles, args.budget, json.loads(data) if data is not None else None
    )
    for folder, result in zip(args.folders, report["panels"], strict=True):
        ledger = folder / "exclusions.json"
        if ledger.is_file():
            raw = ledger.read_bytes()
            info = json.loads(raw)
            result["ledger_sha256"] = digest(raw)
            if "source_shape" in info and "missing_per_excluded_assay" in info:
                result["scope"] = (
                    f"Source grid {info['source_shape']}. Import excluded {len(info['excluded_compounds'])} compounds and {len(info['missing_per_excluded_assay'])} incomplete assays."
                )
            else:
                result["scope"] = f"Import excluded {len(info)} compounds."
    report["evidence_sha256"] = digest(data) if data is not None else None
    write_report(report, args.out)
    print(args.out / "report.html")


if __name__ == "__main__":
    main()
