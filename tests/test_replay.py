import numpy as np


def test_disclosure():
    from kinasescout.research.replay import predict_fold

    rng = np.random.default_rng(8)
    train = rng.random((12, 14))
    sim = np.eye(12) * 0.8 + 0.2
    query = rng.random((1, 14))

    def run(q):
        def reveal(o):
            return q[:, o]

        return predict_fold(
            train,
            sim,
            np.arange(12),
            np.ones((1, 12)) * 0.1,
            reveal,
            list("ABCDEFGHIJKLMN"),
            0.9,
            {},
            True,
        )

    o, u, pred = run(query)
    query[:, u] = 1 - query[:, u]
    assert pred == run(query)[2]
    for rec in pred:
        assert not set(rec["picks"]) & set(o)
        assert len(set(rec["picks"])) == 5
    query[:, o] = 0.99
    assert run(query)[2] != pred


def test_paired():
    from kinasescout.research.gates import effects

    a = effects([1, 0, 0, 1], [0, 1, 1, 1], ["a", "a", "b", "c"])
    assert a["wins"] == 2 and a["losses"] == 1 and a["net"] == 1
    assert a["delta_pp"] == 25 and min(a["drop_net"].values()) == 0
    assert a["macro_pp"] == 100 / 3 or np.isclose(a["macro_pp"], 100 / 3)


def test_no_promotion_by_proxy():
    from kinasescout.research.gates import decide

    mock = {"success": 80, "net": 37, "macro_pp": 10.0}
    results = {
        k: dict(
            methods=dict(proxy_onehot=mock, proxy_family={"success": 43}),
            permutations={"proxy": dict(q95=44, count=199)},
        )
        for k in ("supplied90", "morgan90", "union60")
    }
    decisions = decide(results, ["core", "gnn", "esm"], {"gnn": "missing", "esm": "missing"})
    assert all(row["status"] != "passed_internal" for row in decisions)
    assert all(row["success"] is None for row in decisions if row["status"] == "blocked")
