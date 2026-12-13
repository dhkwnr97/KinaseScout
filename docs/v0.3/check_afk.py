"""Offline source adapter for the noncommercial Q96FF9 T105 example. No network access."""

import csv
import json
import sys
from pathlib import Path

from kinasescout.afk import MAP, PAIR, SITE
from kinasescout.reference import digest
from kinasescout.research.inputs import require, save, sha


def example(source, output):
    fasta = source / "afk-Q96FF9.fasta"
    response = source / "afk-Q96FF9.json"
    title, *lines = fasta.read_text().splitlines()
    seq = "".join(lines)
    require("|Q96FF9|" in title and "OX=9606" in title and seq[104] == "T", "Unexpected substrate")
    data = json.loads(response.read_bytes())
    require(
        data["license"]["url"] == "https://creativecommons.org/licenses/by-nc/4.0/", "Review terms"
    )
    site = [
        r
        for r in data["results"]
        if r["substrate_accession"] == "Q96FF9"
        and r["unp_residue_number"] == 105
        and r["unp_residue_name"] == "T"
    ]
    require(len(site) == 1, "Expected a single T105 annotation")
    source_url = "https://alphafold.ebi.ac.uk/api/kinase-annotations/Q96FF9"
    key = [9606, "Q96FF9", "canonical", digest(seq.encode()), "T", 105]
    output.mkdir(parents=True)

    def write(name, rows):
        with (output / name).open("x", encoding="utf8", newline="") as stream:
            csv.writer(stream).writerows(rows)

    write("sites.csv", [SITE + ["sequence"], key + [seq]])
    rows = [SITE + PAIR]
    for kinase in site[0]["kinases"]:
        if kinase["kinase_taxid"] != 9606:
            continue
        rows.append(
            key
            + [
                kinase["kinase_accession"],
                "canonical",
                None,
                kinase.get("score"),
                site[0]["site_prediction_confidence"],
                "top_k",
                source_url,
                "snapshot-sha256-" + sha(response),
                "CC BY-NC 4.0",
            ]
        )
    write("afk.csv", rows)
    write(
        "kinases.csv",
        [
            MAP,
            [
                "PLK1",
                9606,
                "P53350",
                "canonical",
                "verified",
                "https://www.ebi.ac.uk/chembl/explore/assay/CHEMBL1962097",
            ],
        ],
    )
    save(
        output / "sources.json",
        {
            source_url: sha(response),
            "https://rest.uniprot.org/uniprotkb/Q96FF9.fasta": sha(fasta),
            "scope": "PLK1 accession identity only. Canonical reference coordinates, assay construct unknown.",
        },
    )


if __name__ == "__main__":
    example(Path(sys.argv[1]), Path(sys.argv[2]))
