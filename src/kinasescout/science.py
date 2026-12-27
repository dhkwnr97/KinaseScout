"""Descriptive-only PKIS1 assay context and training evidence."""

import csv
from functools import lru_cache
from importlib.resources import files

import numpy as np

from .reference import ACTIVITY, DISTANCE, HASHES, Panel, digest


@lru_cache(maxsize=1)
def _catalog():
    data = files("kinasescout").joinpath("assays.csv").read_bytes().replace(b"\r\n", b"\n")
    if digest(data) != "88101072d56b753439817cf7473c190975c0ca07ec1cdb0928d5f17aa1e7e1d4":
        raise ValueError("PKIS1 assay context checksum mismatch.")
    records = {}
    for row in csv.DictReader(data.decode("utf8").splitlines()):
        key = row.pop("assay")
        for field in ("condition_row", "heatmap_column", "nanosyn"):
            row[field] = int(row[field])
        for field in ("atp_uM", "enzyme_nM", "hours", "control_sd_pct"):
            row[field] = float(row[field])
        records[key] = dict(
            **row,
            species="Homo sapiens",
            compound_uM=1,
            source="10.1038/nbt.3374, workbook 3",
            control_n=192,
            readout="Nanosyn mobility shift",
            study_measurements_per_dose=1,
            atp_km_uM=None,
            substrate=None,
            construct_verified=False,
            isoform=None,
            mutation=None,
            boundaries=None,
            activation=None,
            partner=None,
            used_for_ranking=False,
        )
    return records


def assay_context(panel: Panel, picks: list[str]) -> dict:
    """Only describe the pinned panel. A condition match cannot verify a construct."""
    if (
        not picks
        or panel.version != "pkis1-p0"
        or any(panel.hashes.get(k) != HASHES[k] for k in (ACTIVITY, DISTANCE))
    ):
        return {}
    records = _catalog()
    return {k: records[k].copy() for k in picks if k in records}


def neighbors(panel, train, weights, picks):
    """Trace the baseline's positive-weight neighbors in training ID order on ties."""
    if not picks or panel.activity is None:
        return []
    indices = [(k, panel.assays.index(k)) for k in picks]
    return [
        dict(
            reference_id=panel.compounds[train[i]],
            similarity=float(weights[i]),
            inhibition_pct={k: float(100 * panel.activity[train[i], j]) for k, j in indices},
        )
        for i in np.argsort(-weights, kind="stable")[:5]
        if weights[i] > 0
    ]
