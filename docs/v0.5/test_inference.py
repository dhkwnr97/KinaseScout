import numpy as np
import pytest
from inference import integrate, standardize


def test_train_only_scale_and_constant_drop():
    train = np.array([[1, 2, 1], [3, 2, 0]], float)
    tr, te, spec = standardize(train, np.array([[9, 6, 1.0]]))
    assert tr.tolist() == [[-1, 1], [1, 0]]
    assert te.tolist() == [[7, 1]]
    assert spec["kept"] == [0, 2]


def test_integrate_random_intercept():
    eta = np.array([[0.0, 2.0, -2.0]])
    p = integrate(eta, np.array([1.0]))
    assert p[0] == pytest.approx(0.5)
    assert p[1] + p[2] == pytest.approx(1.0)
    assert 0.5 < p[1] < 0.88
    assert integrate(eta, np.zeros(1))[1] == pytest.approx(0.880797078)
