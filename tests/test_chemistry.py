import numpy as np
import pytest

from kinasescout.chemistry import morgan
from kinasescout.reference import Panel, toy

pytest.importorskip("rdkit")


def test_parent_handling_is_symmetric_and_unknown_mixtures_fail():
    ref = toy()
    panel = Panel(
        "test",
        ["X", "Y"],
        ref.assays,
        ref.hits[:2],
        ref.similarity[:2, :2],
        {},
        {"X": "Cl.CCO", "Y": "CCN"},
    )
    matrix, sim, _ = morgan(panel, "OCC.Cl")
    assert sim[0] == 1.0
    np.testing.assert_allclose(matrix[0], sim)
    with pytest.raises(ValueError):
        morgan(panel, "CCO.CCN")
