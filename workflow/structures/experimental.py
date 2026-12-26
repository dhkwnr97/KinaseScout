"""Offline, evidence-only extraction of a bounded public AKT pilot.

Run from the repository root in the audit + chem environment. The imported
assay metadata has no independent construct review. Nothing here is eligible
for numerical assay predictions or for fitting a fold.
"""

import argparse
import csv
import hashlib
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

TARGETS = {1: "AKT1", 2: "AKT2", 3: "AKT3"}
AMINO = dict(
    zip(
        "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
        "ARNDCQEGHILKMFPSTWYV",
        strict=True,
    )
)
CAN = "data/raw/informers-1.0.2/data/compounds/pkis1_uniq_tested.can"
AUDIT = "tmp/rc-audit/manifest.json"
TARGET_MANIFEST = "tmp/rc-targets/manifest.json"
MAPPING = "tmp/rc-targets/mapping.tsv"


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def verified(path, digest):
    data = path.read_bytes()
    require(
        hashlib.sha256(data).hexdigest() == digest.lower(), f"Input hash mismatch for {path.name}"
    )
    return data


def chemistry(smiles):
    mol = Chem.MolFromSmiles(smiles)
    require(mol is not None, "Invalid SMILES")
    parent = rdMolStandardize.FragmentParent(mol)
    key = Chem.MolToInchiKey(mol)
    parent_key = Chem.MolToInchiKey(parent)
    require(len(key) == len(parent_key) == 27, "Invalid full InChIKey")
    return dict(
        smiles=smiles,
        isomeric_smiles=Chem.MolToSmiles(mol, isomericSmiles=True),
        inchikey=key,
        parent_smiles=Chem.MolToSmiles(parent, isomericSmiles=True),
        parent_key=parent_key,
        multifragment=len(Chem.GetMolFrags(mol)) > 1,
    )


def compounds(can, pc):
    source = [line.split() for line in can.splitlines()[:3]]
    lookup = {str(r["CID"]): r for r in pc}
    require(
        len(pc) == len(source) == 3 and set(lookup) == {cid for _, cid in source}, "CID mismatch"
    )
    for smiles, cid in source:
        row = lookup[cid]
        original = chemistry(smiles)
        public = chemistry(row["SMILES"])
        require(public["inchikey"] == row["InChIKey"], "PubChem structure/key conflict")
        if original["inchikey"] == public["inchikey"]:
            status = "full_key_match"
        elif original["parent_key"] == public["parent_key"]:
            status = "parent_only"
        else:
            status = "unresolved"
        yield dict(
            source="PKIS1 .can",
            source_id=cid,
            cid=cid,
            **original,
            pubchem_smiles=row["SMILES"],
            pubchem_inchikey=row["InChIKey"],
            status=status,
        )


def contact(bits, observed):
    require(len(bits) == 7 and set(bits) <= {"0", "1"}, "Invalid KLIFS contact block")
    return "1" in bits if observed else None


def coordinates(lines, chain):
    """Only unambiguous protein alpha carbons in single-model PDB files."""
    coords = {}
    for line in lines:
        require(not line.startswith("MODEL "), "Multi-model PDB unsupported")
        if not (line.startswith("ATOM  ") and line[21] == chain and line[12:16].strip() == "CA"):
            continue
        pos = line[22:27].strip()
        if float(line[54:60]) <= 0:
            continue
        require(pos not in coords and not line[16].strip(), "Ambiguous alpha carbon")
        xyz = [float(line[i : i + 8]) for i in (30, 38, 46)]
        require(all(map(math.isfinite, xyz)), "Nonfinite coordinates")
        coords[pos] = (AMINO[line[17:20]], *xyz)
    return coords


def select(structures):
    """Select two unambiguous inhibitor candidates per kinase for QC only."""
    chosen = []
    rejected = []
    seen = set()
    counts = Counter()
    for r in sorted(
        structures,
        key=lambda s: (
            s["kinase_ID"],
            -s["quality_score"],
            s["resolution"] or 99,
            s["pdb"],
            s["chain"],
            s["structure_ID"],
        ),
    ):
        name = TARGETS[r["kinase_ID"]]
        require(r["kinase"] == name and r["species"] == "Human", "Unexpected target")
        if r["allosteric_ligand"] or not r["ligand"]:
            reason = "allosteric_or_no_orthosteric_ligand"
        elif r["ligand"] in {"ANP", "ATP", "ADP"}:
            reason = "nucleotide"
        elif r["alt"]:
            reason = "alternate_conformer"
        elif (r["DFG"], r["aC_helix"]) != ("in", "in"):
            reason = "outside_in_in_pilot"
        elif r["pdb"].upper() in seen:
            reason = "same_experiment"
        elif counts[name] >= 2:
            reason = "pilot_cap"
        else:
            chosen.append(r)
            seen.add(r["pdb"].upper())
            counts[name] += 1
            continue
        rejected.append(
            dict(
                assay_id=name,
                pdb_id=r["pdb"].upper(),
                structure_id=r["structure_ID"],
                reason=reason,
            )
        )
    return chosen, rejected


def assays(inputs):
    """Check assay order and the accession to KLIFS link independently of PDB availability."""
    audit = json.loads(inputs[AUDIT])
    meta = json.loads(inputs[TARGET_MANIFEST])
    require(hashlib.sha256(inputs[AUDIT]).hexdigest() == meta["audit"], "Audit mismatch")
    require(
        hashlib.sha256(inputs[MAPPING]).hexdigest() == meta["files"]["mapping.tsv"],
        "Mapping mismatch",
    )
    lookup = defaultdict(list)
    for source in meta["sources"]:
        key = hashlib.sha256(source["url"].encode()).hexdigest()
        item = json.loads((Path("tmp/klifs03") / (key + ".json")).read_bytes())
        body = item.pop("payload")
        require(
            item == source and hashlib.sha256(body.encode()).hexdigest() == source["sha256"],
            "KLIFS cache mismatch",
        )
        for rec in json.loads(body):
            if rec["species"] == "Human":
                lookup[rec["uniprot"]].append(rec)
    rows = list(csv.DictReader(inputs[MAPPING].decode().splitlines(), delimiter="\t"))
    require(
        len(rows) == len(set(audit["order"])) == 192
        and [r["assay_id"] for r in rows] == audit["order"],
        "Assay order mismatch",
    )
    for r in rows:
        ref = audit["assays"][r["assay_id"]]
        require(
            r["uniprot"] == ref["uniprot"]
            and r["taxon"] == "9606"
            and ref["species"] == "Homo sapiens",
            "Assay identity mismatch",
        )
        matches = lookup[r["uniprot"]]
        if r["klifs_id"]:
            require(
                len(matches) == 1
                and str(matches[0]["kinase_ID"]) == r["klifs_id"]
                and matches[0]["pocket"] == r["pocket"],
                "KLIFS target conflict",
            )
            reason = "construct_unverified"
        elif "variant" in r["description"]:
            reason = "variant_unresolved"
        elif len(matches) > 1:
            reason = "multiple_klifs_matches"
        else:
            reason = "missing_klifs_id"
        require(r["mapping_status"] == "ambiguous", "Unexpected source status, review required")
        yield dict(
            r,
            chembl_id=ref["chembl"],
            species=ref["species"],
            eligible=False,
            reason=reason,
            klifs_matches=len(matches),
            availability="outside_pilot",
        )


def extract(r, assay, raw, ifp, types):
    sid = r["structure_ID"]
    pdb = r["pdb"].upper()
    chain = r["chain"]
    ligand = r["ligand"]
    lines = raw[pdb + ".pdb"].decode().splitlines()
    entry = json.loads(raw[pdb + ".json"])
    desc = json.loads(raw[ligand + ".json"])["rcsb_chem_comp_descriptor"]
    require(
        entry["rcsb_id"] == pdb and entry["exptl"][0]["method"] == "X-RAY DIFFRACTION",
        "PDB mismatch",
    )
    require(
        desc["comp_id"] == ligand and str(r["kinase_ID"]) == assay["klifs_id"],
        "Target or ligand mismatch",
    )
    require(
        len(
            {
                line[22:27]
                for line in lines
                if line.startswith("HETATM") and line[17:20].strip() == ligand and line[21] == chain
            }
        )
        == 1,
        "Ligand placement conflict",
    )
    dbrefs = [line.strip() for line in lines if line.startswith("DBREF ") and line[12] == chain]
    require(
        any(
            line.split()[1] == pdb and line.split()[5:7] == ["UNP", assay["uniprot"]]
            for line in dbrefs
        ),
        "DBREF mismatch",
    )
    chem = chemistry(desc["SMILES_stereo"])
    require(chem["inchikey"] == desc["InChIKey"], "CCD chemistry conflict")
    coords = coordinates(lines, chain)
    aligned = json.loads(raw[f"interactions_match_residues_{sid}.json"])
    require(
        [a["index"] for a in aligned] == list(range(1, 86))
        and len(r["pocket"]) == 85
        and len(ifp) == 595,
        "Invalid alignment or IFP",
    )
    residues = []
    contacts = []
    used = set()
    for a, aa in zip(aligned, r["pocket"], strict=True):
        pos = a["index"]
        num = a["Xray_position"]
        observed = num in coords and aa in AMINO.values()
        residue, x, y, z = coords[num] if observed else (None, None, None, None)
        if observed:
            require(aa == residue and num not in used, "Pocket/coordinate conflict")
            used.add(num)
        base = dict(structure_id=sid, position=pos, observed=observed)
        residues.append(
            dict(
                **base,
                klifs_position=a["KLIFS_position"],
                author_position=num,
                residue=residue,
                klifs_residue=aa,
                x=x,
                y=y,
                z=z,
            )
        )
        bits = ifp[7 * (pos - 1) : 7 * pos]
        value = contact(bits, observed)
        contacts.append(
            dict(
                **base,
                ligand_id=ligand,
                site="ATP",
                contact=value,
                fingerprint=bits if observed else None,
                contact_types=[t for t, b in zip(types, bits, strict=True) if b == "1"]
                if observed
                else None,
            )
        )
    summary = dict(
        structure_id=sid,
        assay_id=r["kinase"],
        klifs_id=r["kinase_ID"],
        pdb_id=pdb,
        experiment_id=pdb,
        chain=chain,
        uniprot=assay["uniprot"],
        dbrefs=dbrefs,
        sequence_differences=[
            line.strip() for line in lines if line.startswith("SEQADV") and line[16] == chain
        ],
        modifications=[
            line.strip() for line in lines if line.startswith("MODRES") and line[16] == chain
        ],
        dfg=r["DFG"],
        alpha_c=r["aC_helix"],
        resolution=r["resolution"],
        release_date=entry["rcsb_accession_info"]["initial_release_date"][:10],
        revision_date=entry["rcsb_accession_info"]["revision_date"][:10],
        ligand_id=ligand,
        ligand_smiles=desc["SMILES_stereo"],
        **chem,
        site="ATP",
        quality_score=r["quality_score"],
        observed=len(used),
        contacts=sum(c["contact"] is True for c in contacts),
        mapping_status="ambiguous",
        eligible=False,
        reason=assay["reason"],
    )
    return summary, residues, contacts


def write_rows(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def build(snapshot, out):
    """Read only pinned local files. No network operations or inhibition labels."""
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    start = json.loads((snapshot / "start.json").read_bytes())
    receipt = json.loads((snapshot / "snapshot_manifest.json").read_bytes())
    require(start["run_id"] == receipt["snapshot_id"], "Snapshot mismatch")
    pins = {r["file"].replace("\\", "/").removeprefix("./"): r["sha256"] for r in start["inputs"]}
    inputs = {key: verified(Path(key), pins[key]) for key in [AUDIT, MAPPING, TARGET_MANIFEST, CAN]}
    raw = {}
    for record in receipt["records"]:
        name = record["file"]
        require(Path(name).name == name and name not in raw, "Invalid raw filename")
        raw[name] = verified(snapshot / "raw" / name, record["sha256"])
    table = {r["assay_id"]: r for r in assays(inputs)}
    compound_map = list(
        compounds(
            inputs[CAN].decode(), json.loads(raw["pubchem.json"])["PropertyTable"]["Properties"]
        )
    )
    structures = json.loads(raw["structures.json"])
    chosen, excluded = select(structures)
    ifps = json.loads(raw["interactions_get_IFP_2544,2540,1922,1913.json"])
    by_id = {row["structure_ID"]: row["IFP"] for row in ifps}
    require(
        len(by_id) == len(ifps) and set(by_id) == {r["structure_ID"] for r in chosen},
        "Unexpected KLIFS structure IDs",
    )
    types = json.loads(raw["interactions_get_types.json"])
    require([int(t["position"]) for t in types] == list(range(1, 8)), "Unexpected IFP types")
    manifest = []
    residues = []
    contacts = []
    for r in chosen:
        summary, res, con = extract(
            r, table[r["kinase"]], raw, by_id[r["structure_ID"]], [t["name"] for t in types]
        )
        manifest.append(summary)
        residues.extend(res)
        contacts.extend(con)
    coverage = []
    for name, row in table.items():
        examples = [m for m in manifest if m["assay_id"] == name]
        available = (
            sum(r["kinase"] == name for r in structures) if name in TARGETS.values() else None
        )
        if examples:
            row.update(
                availability="qc_only",
                pdb_id="|".join(m["pdb_id"] for m in examples),
                chain="|".join(m["chain"] for m in examples),
            )
        elif available is not None:
            row["availability"] = "no_structure_returned" if not available else "all_filtered"
        row["klifs_structure_ids"] = "|".join(str(m["structure_id"]) for m in examples)
        coverage.append(
            dict(
                assay_id=name,
                family=row["family"],
                availability=row["availability"],
                structures_returned=available,
                extracted=len(examples),
                eligible=0,
                k3_supported=False,
                reason=row["reason"],
            )
        )
        excluded.append(dict(assay_id=name, pdb_id="", structure_id="", reason=row["reason"]))
    sample = set(random.Random(start["seed"]).sample(list(table), 30))
    review = [
        dict(
            assay_id=name,
            uniprot=r["uniprot"],
            klifs_id=r["klifs_id"],
            reason=r["reason"],
            random_sample=name in sample,
            reviewer="pending",
            verdict="pending",
        )
        for name, r in table.items()
        if name in sample or r["reason"] != "construct_unverified"
    ]
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in [
        ("assay_map", list(table.values())),
        ("compound_map", compound_map),
        ("coverage", coverage),
        ("exclusions", excluded),
        ("review_queue", review),
    ]:
        write_rows(out / f"{name}.csv", rows)
    with (out / "structure_manifest.jsonl").open("x", encoding="utf-8") as f:
        for m in manifest:
            f.write(json.dumps(m, sort_keys=True) + "\n")
    for name, rows in [("residue_map", residues), ("ligand_contacts", contacts)]:
        with (out / f"{name}.parquet").open("xb") as f:
            pq.write_table(pa.Table.from_pylist(rows), f)
    report = dict(
        assays=len(table),
        reasons=Counter(r["reason"] for r in table.values()),
        retrieved=len(structures),
        selected=len(manifest),
        aligned=len(residues),
        observed=sum(r["observed"] for r in residues),
        contacts=sum(c["contact"] is True for c in contacts),
        compound_status=Counter(c["status"] for c in compound_map),
        eligible=0,
        pyarrow=pa.__version__,
        rdkit=rdBase.rdkitVersion,
    )
    with (out / "extraction.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, sort_keys=True, indent=2)
    return report


def distances(lines, chain, ligand):
    """Minimum heavy-atom separation for diagnostics, never used to replace an IFP."""
    protein = defaultdict(list)
    bound = []
    for line in lines:
        if not line.startswith(("ATOM  ", "HETATM")) or line[21] != chain:
            continue
        if line[76:78].strip() in {"", "H", "D"} or float(line[54:60]) <= 0:
            continue
        xyz = tuple(float(line[i : i + 8]) for i in (30, 38, 46))
        if line.startswith("ATOM  "):
            protein[line[22:27].strip()].append(xyz)
        elif line[17:20].strip() == ligand:
            bound.append(xyz)
    if not bound:
        return {}
    return {n: min(math.dist(a, b) for a in atoms for b in bound) for n, atoms in protein.items()}


def audit_geometry(snapshot, out):
    """Check the alignment of experimental atoms and contact labels without fitting a cutoff."""
    receipt = json.loads((snapshot / "snapshot_manifest.json").read_bytes())
    pins = {r["file"]: r["sha256"] for r in receipt["records"]}
    manifest = [
        json.loads(line) for line in (out / "structure_manifest.jsonl").read_text().splitlines()
    ]
    by_id = {r["structure_id"]: r for r in manifest}
    by_residue = {}
    for sid, s in by_id.items():
        name = s["pdb_id"] + ".pdb"
        lines = verified(snapshot / "raw" / name, pins[name]).decode().splitlines()
        by_residue[sid] = distances(lines, s["chain"], s["ligand_id"])
    residues = pq.read_table(out / "residue_map.parquet", use_threads=False).to_pylist()
    contacts = pq.read_table(out / "ligand_contacts.parquet", use_threads=False).to_pylist()
    checks = []
    for r, c in zip(residues, contacts, strict=True):
        require(
            all(r[k] == c[k] for k in ("position", "structure_id", "observed")),
            "Contact alignment mismatch",
        )
        sid = r["structure_id"]
        s = by_id[sid]
        require(s["ligand_id"] == c["ligand_id"], "Ligand mismatch")
        d = by_residue[sid].get(r["author_position"]) if r["observed"] else None
        checks.append(
            dict(
                structure_id=sid,
                pdb_id=s["pdb_id"],
                chain=s["chain"],
                ligand_id=s["ligand_id"],
                position=r["position"],
                author_position=r["author_position"],
                contact=c["contact"],
                min_distance_angstrom=d,
                reviewer="pending",
            )
        )
    positive = [r["min_distance_angstrom"] for r in checks if r["contact"]]
    require(all(d is not None for d in positive), "Contact lacks supporting coordinates")
    write_rows(out / "geometry_qc.csv", checks)
    result = dict(
        nonzero_positions=len(positive),
        max_positive_distance=max(positive, default=None),
        review_structures=len(by_id),
    )
    with (out / "geometry_qc.json").open("x", encoding="utf-8") as f:
        json.dump(result, f, sort_keys=True, indent=2)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(build(args.snapshot, args.output), indent=2))
    print(json.dumps(audit_geometry(args.snapshot, args.output), indent=2))
