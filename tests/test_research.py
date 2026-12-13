from pathlib import Path

import numpy as np
import pytest

P = Path("docs/v0.3/protocol.json")


def test_protocol(tmp_path):
    from kinasescout.research.inputs import protocol

    source = P.read_text()
    assert protocol(P)["primary"]["n"] == 323
    for value in [
        source.replace("0.5", "NaN"),
        source.replace("0.5", "1.1"),
        '{"extra":0,' + source[1:],
        '{"primary":{},' + source[1:],
        source.replace("true", "1"),
    ]:
        file = tmp_path / "bad.json"
        file.write_text(value)
        with pytest.raises(ValueError):
            protocol(file)


def test_real_audit(tmp_path):
    from kinasescout.research.inputs import audit

    if not Path("data/raw/PKIS").exists():
        pytest.skip("Local development data only")
    pytest.importorskip("openpyxl")
    pytest.importorskip("rdkit")
    result = audit(Path("."), P, tmp_path / "audit", external=False)
    assert result["primary"]["n"] == 323 and result["primary"]["missing"] == 44
    assert len(result["assays"]) == 192


def test_hands():
    from kinasescout.residuals import adjust, crossfit

    b = np.array([0.2, 0.4])
    cov = np.array([[1, 0.5], [0.5, 1]])
    args = (b, np.zeros(2), cov)
    assert adjust(*args, {0: 1.0})[1] == pytest.approx(0.5)
    for obs, eta in [({}, 1), ({0: 1}, 0)]:
        np.testing.assert_array_equal(adjust(*args, obs, eta=eta), b)
    assert adjust(*args, {0: 0.8})[1] != adjust(*args, {0: 0.1})[1]
    x = np.array([[1.0, 0], [1.0, 0], [0.0, 1]])
    np.testing.assert_allclose(crossfit(x, np.ones((3, 3)), np.array([1, 1, 2])), 1 - x)
    with pytest.raises(ValueError):
        crossfit(x, np.eye(3), np.ones(3))


def test_batch():
    from kinasescout.selectors import select

    y = np.array([[1, 1, 0], [1, 1, 0], [0, 0, 1]], bool)
    args = (y, np.array([0.4, 0.3, 0.3]), {}, np.array([0.8, 0.5, 0.2]), ["A", "B", "C"], [0, 1, 2])
    a, b = select(*args, 2)
    assert a[0] == [0, 1] and b[0] == [0, 2]
    assert select(*args, 1)[0][0] == select(*args, 1)[1][0]
    assert len(select(*args, 5)[1][0]) == 3


def test_pockets():
    from kinasescout.pockets import kernels, shuffles

    s = ["A" * 85, "C" * 85, "AC" * 41 + "AA-"]
    k = kernels(s, ["a", "a", "b"])
    assert k["onehot"][0, 1] == 0
    for g in k.values():
        assert np.linalg.eigvalsh(g).min() >= -1e-8
        np.testing.assert_allclose(g.diagonal(), 1)
    assert len(list(shuffles(k["onehot"], ["a", "a", "b"], ["a", "b", "c"], attempts=50))) == 1


def test_sealed():
    from kinasescout.research.external import metadata

    class Sheet:
        def iter_rows(self, **kw):
            assert kw["max_row"] <= 9 and kw["min_row"] == 9
            return iter([("drug", "WT")])

    class Info:
        def iter_rows(self, **kw):
            return iter([])

    metadata({"Table S1": Info(), "Table S2": Info(), "Table S4": Sheet()})


def test_pilots():
    from kinasescout.research.esm import pool
    from kinasescout.research.gnn import masked_loss

    x = np.array([[99.0, 99.0], [1.0, 0], [0.0, 1], [99.0, 99.0]])
    np.testing.assert_allclose(pool(x, [1, None], 2)[0], [1, 0])
    with pytest.raises(ValueError):
        pool(x, [0], 2)
    assert masked_loss(np.array([[1.0, np.nan], [1.0, 3.0]]), np.zeros((2, 2))) == 5
