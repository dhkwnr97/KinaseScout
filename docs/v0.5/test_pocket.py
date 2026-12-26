"""Numerical contract of the experimental Atlas, independent of network access."""

from datetime import date

import numpy as np
import pytest
from pocket import allowed, contact, geometry, sequence, weights


def test_geometry_and_masks():
    rng = np.random.default_rng(2)
    x = rng.normal(size=(85, 3))
    y = x @ np.linalg.qr(rng.normal(size=(3, 3)))[0] + 12
    assert geometry(x, x, 1) == 1
    assert geometry(x, y, 1) == pytest.approx(1, abs=1e-6)
    assert geometry(x, x, None) is None
    y[70:] = np.nan
    assert geometry(x, y, 1) == pytest.approx(1)
    assert geometry(x, y, 1, 80) is None
    y[69] = np.nan
    assert geometry(x, y, 1) is None
    assert geometry(x, y, 1, 60) == pytest.approx(1)
    assert sequence("AK", [None, "K"]) == 1
    assert sequence("AK", [None, None]) is None


def test_contact():
    w = [0.8, 0.1, 0.1, 0]
    assert sequence("ABCD", "AQQD") == sequence("ABCD", "QBCQ") == 0.5
    assert contact("ABCD", "AQQD", w)["score"] == pytest.approx(0.8)
    assert contact("ABCD", "QBCQ", w)["score"] == pytest.approx(0.2)
    assert contact("AB", ["A", None], [0.799, 0.201])["score"] is None
    assert contact("AB", ["A", None], [0.800, 0.200])["score"] == 1
    assert contact("AB", "AB", [0, 0])["reason"] == "zero_weight"
    assert contact("AB", "AB", w[:2], positive=False)["score"] is None
    with pytest.raises(ValueError):
        contact("AB", "AB", [-0.1, 0.2])


def test_template_filter_precedes_weighting():
    def row(i, **kw):
        base = dict(
            eligible=True,
            series="train",
            parent_key=str(i),
            experiment_id=str(i),
            structure_id=i,
            release_date="2019-01-01",
            site="ATP",
            assay_id="AKT2",
            similarity=0.5,
            contacts=[True, None, False],
        )
        return base | kw

    templates = [
        row(1),
        row(2, experiment_id="1"),
        row(3, series="held"),
        row(4, parent_key="held"),
        row(5, release_date="2021-01-01"),
        row(6, site="other"),
        row(7, eligible=False),
        row(8, series=None),
        row(9, parent_key="1"),
    ]

    def fit():
        return allowed(templates, {"held"}, {"held"}, date(2020, 1, 1))

    assert fit() == [templates[0]]
    templates[2]["contacts"] = [False, True, True]
    w, info = weights(fit())
    np.testing.assert_allclose(w, [1, np.nan, 0], equal_nan=True)
    assert info["effective_n"] == 1
    w, info = weights([row(10, similarity=1, contacts=[False, True, True]), row(1)])
    np.testing.assert_allclose(w, [0.2, 1, 0.8])
    assert info["effective_n"] == pytest.approx(1.25**2 / 1.0625)
    assert weights([row(0, similarity=0)])[1]["effective_n"] == 0

    key = "ZSKFBGIRLVOQAD-MUAVYFROSA-N"
    block = key[:14]
    ligand = row(11, parent_key=key, series=0)
    assert allowed([ligand], set(), set(), date.today()) == [ligand]
    assert allowed([ligand], set(), {block}, date.today()) == []
    same = row(12, parent_key=block)
    assert allowed([ligand, same], set(), set(), date.today()) == [ligand]
    assert allowed([same], set(), {key}, date.today()) == []
