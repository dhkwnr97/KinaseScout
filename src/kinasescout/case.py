"""Parse an immutable snapshot of one local case, including its assay mask."""

import csv
import io
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import median

from .reference import Panel, digest

COMPOUNDS = "compound_id reference_id smiles primary_target_id primary_source".split()
PANEL = "assay_id target_id construct assay_type concentration_uM eligible".split()
OBS = "compound_id assay_id concentration_uM inhibition_pct source_id replicate_id".split()
FILES = ("compounds.csv", "panel.csv", "observations.csv", "config.json")

# Shared accessions in docs/v0.5/construct_grades.csv. Group only for primary
# exclusion. Never pool measurements or treat splice assays as interchangeable.
_SPLICE_TARGETS = {
    "LYNA": ("LYN", "P07948"),
    "LYNB": ("LYN", "P07948"),
    "PKC.beta1": ("PRKCB", "P05771"),
    "PKC.beta2": ("PRKCB", "P05771"),
}


def _target_aliases(panel: Panel, assay: str) -> tuple[str, ...]:
    if panel.version == "pkis1-p0" and assay in _SPLICE_TARGETS:
        return (*_SPLICE_TARGETS[assay], assay)
    return (assay,)


@dataclass(frozen=True)
class Case:
    compound: str
    reference_id: str
    smiles: str
    budget: int
    minimum: float
    observed: dict[str, float]
    sources: dict[str, str]
    excluded: dict[str, str]
    candidates: list[str]
    warnings: list[str]
    hashes: dict[str, str]
    input_id: str


def initialize(folder: Path, panel: Panel, reference_id: str = "", smiles: str = "") -> None:
    """Create a new case without replacing an existing directory."""
    toy = panel.version == "toy-v1"
    if toy:
        if smiles or reference_id:
            raise ValueError("Use a PKIS1 reference for real compounds.")
        compound = ["demo", "Q", "", "A9", "toy"]
    else:
        if bool(smiles) == bool(reference_id) or (
            reference_id and reference_id not in panel.compounds
        ):
            raise ValueError("Supply one PKIS1 ID or one SMILES string.")
        compound = ["query", reference_id, smiles, "", ""]
    folder.mkdir(parents=True, exist_ok=False)
    assays = [
        [a, a, f"{panel.version}:{a}", "activity", 1, "false" if toy and a == "A10" else "true"]
        for a in panel.assays
    ]
    obs = [["demo", "A1", 1, 95, "toy", 1], ["demo", "A2", 1, 10, "toy", 1]] if toy else []
    for name, rows in (
        ("compounds.csv", [COMPOUNDS, compound]),
        ("panel.csv", [PANEL, *assays]),
        ("observations.csv", [OBS, *obs]),
    ):
        with (folder / name).open("x", encoding="utf-8", newline="") as stream:
            csv.writer(stream).writerows(rows)
    config = {"budget": 5, "cutoff_pct": 90, "mode": "batch", "reference_version": panel.version}
    (folder / "config.json").write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")


def records(text: str, fields: list[str], name: str) -> list[dict[str, str]]:
    reader = csv.DictReader(io.StringIO(text), strict=True)
    if sorted(reader.fieldnames or []) != sorted(fields):
        raise ValueError(f"{name} requires exactly these columns: {', '.join(fields)}")
    result = []
    for row in reader:
        if None in row or None in row.values():
            raise ValueError(f"Malformed row in {name} at line {reader.line_num}.")
        result.append({k: v.strip() for k, v in row.items()})
    return result


def percent(value: str) -> float:
    number = float(value)
    if not 0 <= number <= 100:
        raise ValueError("Inhibition must be a finite percentage between 0 and 100.")
    return number


def _one_micromolar(value: str) -> bool:
    try:
        return float(value) == 1
    except ValueError:
        return False


def _unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("Duplicate configuration field.")
        result[key] = value
    return result


def _config(text: str, version: str) -> tuple[int, float]:
    obj = json.loads(text, object_pairs_hook=_unique)
    fields = {"budget", "cutoff_pct", "reference_version", "mode"}
    if not isinstance(obj, dict) or not fields <= obj.keys() <= fields | {"min_similarity"}:
        raise ValueError("Missing or unknown configuration field.")
    if obj["mode"] != "batch" or obj["reference_version"] != version or obj["cutoff_pct"] != 90:
        raise ValueError("Use the matching reference, batch mode and a 90% cutoff.")
    budget = obj["budget"]
    minimum = obj.get("min_similarity", 0)
    if type(budget) is not int or not 1 <= budget <= 192:
        raise ValueError("Budget must be an integer from 1 to 192.")
    if type(minimum) not in (float, int) or not 0 <= minimum <= 1:
        raise ValueError("min_similarity must be between 0 and 1.")
    return budget, float(minimum)


def _catalog(rows, panel):
    targets = {}
    excluded = {}
    for n, r in enumerate(rows, 2):
        key = r["assay_id"]
        if key not in panel.assays or key in targets or not r["target_id"]:
            raise ValueError(f"Unknown or duplicate assay or missing target at panel.csv row {n}.")
        if (
            r["assay_type"] != "activity"
            or not _one_micromolar(r["concentration_uM"])
            or r["construct"] != f"{panel.version}:{key}"
            or r["eligible"] not in ("true", "false")
        ):
            raise ValueError(
                f"Incompatible assay, construct, unit or eligibility at panel.csv row {n}."
            )
        aliases = _target_aliases(panel, key)
        if r["target_id"] not in aliases:
            raise ValueError(
                f"Incompatible target_id at panel.csv row {n}. Expected one of {aliases}."
            )
        targets[key] = aliases[0]
        if r["eligible"] == "false":
            excluded[key] = "disabled"
    if not targets:
        raise ValueError("Supply at least one assay in panel.csv.")
    return targets, excluded


def _observations(rows, compound, targets):
    values = defaultdict(dict)
    sources = {}
    for n, r in enumerate(rows, 2):
        key = r["assay_id"]
        rep = r["replicate_id"]
        source = r["source_id"]
        if (
            r["compound_id"] != compound
            or key not in targets
            or not _one_micromolar(r["concentration_uM"])
        ):
            raise ValueError(
                f"Unknown compound, assay or invalid unit at observations.csv row {n}."
            )
        if not source or sources.setdefault(key, source) != source or not rep or rep in values[key]:
            raise ValueError(f"Conflicting sources or replicate IDs at observations.csv row {n}.")
        try:
            values[key][rep] = percent(r["inhibition_pct"])
        except ValueError as err:
            raise ValueError(f"Invalid inhibition_pct at observations.csv row {n}.") from err
    observed = {key: median(values[key].values()) for key in sorted(values)}
    warnings = [
        f"replicates_cross_cutoff:{k}"
        for k in observed
        if min(values[k].values()) < 90 <= max(values[k].values())
    ]
    return observed, sources, warnings


def read(folder: Path, panel: Panel) -> Case:
    files = {}
    hashes = {}
    for name in FILES:
        path = folder / name
        if path.is_symlink() or path.resolve().parent != folder.resolve() or not path.is_file():
            raise ValueError(f"Missing or unsafe case file: {name}")
        with path.open("rb") as stream:
            data = stream.read(2_000_001)
        if len(data) > 2_000_000:
            raise ValueError(f"{name} exceeds 2 MB.")
        hashes[name] = digest(data)
        files[name] = data.decode("utf-8-sig")
    budget, minimum = _config(files["config.json"], panel.version)
    compounds = records(files["compounds.csv"], COMPOUNDS, "compounds.csv")
    if len(compounds) != 1:
        raise ValueError("Use one compound per case.")
    row = compounds[0]
    compound = row["compound_id"]
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,99}", compound):
        raise ValueError(
            "Use a short alphanumeric compound ID with optional dots, dashes or underscores."
        )
    ref, smi = row["reference_id"], row["smiles"]
    if bool(ref) == bool(smi) or (ref and ref not in panel.compounds):
        raise ValueError("Supply exactly one known reference ID or SMILES string.")
    targets, excluded = _catalog(records(files["panel.csv"], PANEL, "panel.csv"), panel)
    declared = row["primary_target_id"]
    primary = next(
        (target for key, target in targets.items() if declared in _target_aliases(panel, key)),
        None,
    )
    if bool(declared) != bool(row["primary_source"]) or (declared and primary is None):
        raise ValueError("A declared primary target requires a matching panel target and source.")
    for key, target in targets.items():
        if primary == target:
            excluded[key] = "primary_target"
    observed, sources, warnings = _observations(
        records(files["observations.csv"], OBS, "observations.csv"), compound, targets
    )
    excluded.update(dict.fromkeys(observed, "observed"))
    if not primary:
        warnings.append("primary_target_unverified")
    if budget != 5:
        warnings.append("outside_hit_at_5_budget")
    if not any(x >= 90 for x in observed.values()):
        warnings.append("no_observed_positive")
    fingerprint = json.dumps([panel.version, panel.hashes, hashes], sort_keys=True).encode()
    return Case(
        compound,
        ref,
        smi,
        budget,
        minimum,
        observed,
        sources,
        excluded,
        sorted(targets.keys() - excluded.keys()),
        warnings,
        hashes,
        digest(fingerprint),
    )
