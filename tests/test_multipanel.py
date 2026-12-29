"""Regression tests for the opt-in single-condition panel reader."""

import numpy as np
import pytest

from kinasescout import multipanel as mp

pytest.importorskip("rdkit")


def sample():
    return mp.Panel(
        dict(
            panel_id="lab",
            version="1",
            endpoint="binding",
            readout="displacement",
            unit="percent",
            higher_is_stronger=True,
            concentration_uM=1,
            comparator=">",
            cutoff=90,
            protocol_id="lab1",
            normalization="identity",
            source="synthetic",
            rights="test",
        ),
        {"b": "CCN", "a": "CCO", "c": "CCC"},
        ["WT", "mutant"],
        np.array([[90, 95], [100, 0], [60, 70]], float),
    )


def test_round_trip(tmp_path):
    p = sample()
    p.export(tmp_path / "bundle")
    q = mp.load(tmp_path / "bundle")
    assert q.score("CCO", 2) == p.score("CCO", 2)
    assert q.score("CCO", 2)["excluded"] == ["a"]
    assert q.score("CCO", 2)["ranking"][0]["assay"] == "mutant"
    assert q.hits[:, 0].sum() == 1
    with (tmp_path / "bundle/observations.csv").open("a") as stream:
        stream.write("invalid")
    with pytest.raises(ValueError, match="digest"):
        mp.load(tmp_path / "bundle")


@pytest.mark.parametrize("value", [np.nan, np.inf, -1, 101])
def test_reject_value(value):
    p = sample()
    x = p.raw.copy()
    x[0, 0] = value
    with pytest.raises(ValueError):
        mp.Panel(p.meta, p.structures, p.assays, x)


def test_control():
    p = sample()
    m = dict(
        p.meta,
        readout="percent_control",
        normalization="100-minus",
        higher_is_stronger=False,
        comparator=">=",
    )
    q = mp.Panel(m, p.structures, p.assays, 100 - p.raw)
    assert q.hits[:, 0].sum() == 2
    np.testing.assert_array_equal(q.activity, p.activity)
    with pytest.raises(ValueError):
        mp.Panel(dict(m, higher_is_stronger=True), p.structures, p.assays, p.raw)


def test_duplicate_and_abstention():
    p = sample()
    with pytest.raises(ValueError):
        mp.Panel(p.meta, dict(p.structures, c="OCC"), p.assays, p.raw)
    with pytest.raises(ValueError):
        p.score("c1ccccc1", 1)


@pytest.mark.parametrize("change", ["duplicate", "absent", "dose", "status", "unknown"])
def test_bad_observations_with_fresh_digest(tmp_path, change):
    import json

    folder = tmp_path / "panel"
    sample().export(folder)
    path = folder / "observations.csv"
    rows = path.read_text().splitlines()
    if change == "duplicate":
        rows.append(rows[1])
    elif change == "absent":
        rows.pop()
    else:
        fields = rows[1].split(",")
        fields[{"dose": 4, "status": 3, "unknown": 1}[change]] = {
            "dose": "2",
            "status": "censored",
            "unknown": "missing",
        }[change]
        rows[1] = ",".join(fields)
    path.write_text("\n".join(rows) + "\n")
    m = folder / "manifest.json"
    meta = json.loads(m.read_bytes())
    meta["SHA256"][path.name] = mp.digest(path.read_bytes())
    m.write_text(json.dumps(meta))
    with pytest.raises(ValueError):
        mp.load(folder)


def test_custom_template_and_validation(tmp_path):
    from kinasescout.custom_panel import example, pack

    example(tmp_path / "lab")
    pack(tmp_path / "lab", tmp_path / "bundle")
    p = mp.load(tmp_path / "bundle")
    assert p.hits.sum() == 2
    assert len(p.manifest_sha256) == 64
    path = tmp_path / "lab" / "protocol.md"
    path.write_text("")
    with pytest.raises(ValueError):
        pack(tmp_path / "lab", tmp_path / "bad")


def test_duplicate_manifest_key(tmp_path):
    sample().export(tmp_path / "panel")
    manifest = tmp_path / "panel" / "manifest.json"
    manifest.write_bytes(b'{"version":"wrong",' + manifest.read_bytes()[1:])
    with pytest.raises(ValueError):
        mp.load(tmp_path / "panel")


def test_raw_readout_equivalence():
    p = sample()
    m = dict(
        p.meta,
        endpoint="enzyme",
        readout="residual_activity",
        normalization="100-minus",
        higher_is_stronger=False,
    )
    q = mp.Panel(m, p.structures, p.assays, 100 - p.raw)
    assert p.score("CCO", 2)["ranking"] == q.score("CCO", 2)["ranking"]
