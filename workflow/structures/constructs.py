"""Cross-check the fixed 44-row PKIS review sample. Never grant structural eligibility."""

import csv
import hashlib
import html
import json
import re
import sys
from collections import Counter
from pathlib import Path

import openpyxl

ALIASES = {
    "AKT2": "AKT2-002",
    "Aurora.C": "AURORA-C",
    "CK1.g1": "CK1-GAMMA1",
    "CK1.g3": "CK1-GAMMA3",
    "GSK3B": "GSK-3-BETA",
    "IKKA": "IKK-ALPHA",
    "PKC.beta1": "PKC-BETA1",
    "PKC.beta2": "PKCB",
    "PKC.eta": "PKC-ETA",
    "PKC.theta": "PKC-THETA",
}


def norm(s):
    return re.sub(
        "[^a-z0-9]", "", s.lower().replace("β", "beta").replace("η", "eta").replace("θ", "theta")
    )


def classify(c, form, note):
    if not c:
        raise ValueError("Missing catalog")
    if "related SKU" in note:
        return "related_only"
    if form == "unresolved":
        return "conflict"
    return "catalog" if form else "identity_only"


def keyed(path, key):
    with path.open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    data = {r[key]: r for r in rows}
    if len(data) != len(rows):
        raise ValueError("Duplicate key")
    return data


def audit(snapshot, folder, out):
    book = Path("data/raw/PKIS/3. PKIS Nanosyn Assay Heatmaps.xlsx")
    if (
        hashlib.sha256(book.read_bytes()).hexdigest()
        != "b3da1e71367f36f1baa9f78bc7a3d88b7a1e3df65bc707877c0e02ca84c007c3"
    ):
        raise ValueError("Workbook drift")
    w = openpyxl.load_workbook(book, read_only=True, data_only=True)
    heat = list(w["PKIS HeatMap 1uM"].iter_rows(max_row=3, values_only=True))
    panel = list(w["Assay and Panel information"].values)
    w.close()
    queue = keyed(snapshot / "review_queue.csv", "assay_id")
    mapping = keyed(snapshot / "assay_map.csv", "assay_id")
    vendor = keyed(Path(__file__).with_name("vendor_evidence.csv"), "catalog")
    result = []
    for name, r in queue.items():
        (col,) = [i for i, k in enumerate(heat[2]) if i >= 4 and norm(k) == norm(name)]
        (row,) = [i for i, k in enumerate(panel) if k[0] == ALIASES.get(name, name)]
        label, atp, enzyme, hours, supplier, c, lot = panel[row]
        c = str(c)
        uid = r["uniprot"]
        aid = mapping[name]["chembl_id"]
        assay = json.loads((folder / f"{aid}.json").read_bytes())
        tid = assay["target_chembl_id"]
        target = json.loads((folder / f"target-{tid}.json").read_bytes())
        u = json.loads((folder / f"{uid}.json").read_bytes())
        if not (
            u["primaryAccession"] == uid
            and u["organism"]["taxonId"] == 9606
            and assay["assay_chembl_id"] == aid
            and target["target_chembl_id"] == tid
            and uid in {x["accession"] for x in target["target_components"]}
            and "1 uM [Nanosyn]" in assay["description"]
            and lot
        ):
            raise ValueError(name)
        domains = [
            f"{x['location']['start']['value']}-{x['location']['end']['value']}"
            for x in u["features"]
            if x["type"] == "Domain"
            and "kinase" in x["description"].lower()
            and "terminal" not in x["description"].lower()
        ]
        data = vendor.get(c, {})
        form, note, url = [data.get(k, "") for k in ("form", "qualification", "url")]
        if supplier == "INVITROGEN":
            url = f"https://www.thermofisher.com/order/catalog/product/{c}"
            raw = (folder / f"{c}.html").read_text(encoding="utf8")
            title = re.search(r'"@type": "Product","name": "([^"]+)', raw) or re.search(
                r'"productTitle":"([^"]+)', raw
            )
            if not title or c not in raw:
                raise ValueError(c)
            text = " ".join(html.unescape(re.sub("<[^>]*>", " ", raw)).split())
            match = re.search(
                r"Amino acid sequence (.{1,35}?) Tag (.{1,16}?) Molecular weight", text
            )
            note = title[1]
            if match:
                form = match[1]
                note += " " + match[2]
            elif c == "PV4819" and "Protein Form: Full Length" in text:
                form = "Full length"
        result.append(
            dict(
                assay_id=name,
                heatmap_column=col + 1,
                nanosyn_id=heat[0][col],
                heatmap_label=heat[2][col],
                panel_row=row + 1,
                panel_label=label,
                supplier=supplier,
                catalog=c,
                lot=lot,
                ATP_uM=atp,
                enzyme_nM=enzyme,
                hours=hours,
                evidence=classify(c, form, note),
                vendor_form=form,
                note=note,
                source=url,
                chembl_assay=aid,
                chembl_target=tid,
                relationship=assay["relationship_type"],
                confidence=assay["confidence_score"],
                variant_record=assay["variant_sequence"] is not None,
                uniprot=uid,
                gene=u["genes"][0]["geneName"]["value"],
                canonical_length=u["sequence"]["length"],
                annotated_domains=";".join(domains),
                klifs_id=r["klifs_id"],
                prior_reason=r["reason"],
                exact_lot_construct="unverified",
                independent_review="pending",
                eligible=False,
            )
        )
    if len(result) != 44 or len({r["panel_row"] for r in result}) != 44:
        raise ValueError("Review denominator mismatch")
    with out.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=result[0])
        writer.writeheader()
        writer.writerows(result)
    print(Counter(r["evidence"] for r in result))


if __name__ == "__main__":
    audit(*map(Path, sys.argv[1:]))
