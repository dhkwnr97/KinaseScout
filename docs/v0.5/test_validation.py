import pytest
from validation import approvals, budget, support


def test_budget_and_no_authority():
    assert budget([0.5, 0.4]) == ([0.5, 0.7], 1.5)
    with pytest.raises(ValueError):
        budget([0.2, 1.1])
    assert approvals()["approved"] == []


def test_support_counts_are_per_list_not_per_assay():
    rows = [
        dict(selected_assays=list("ABCDE"), positive=True, series_id=1),
        dict(selected_assays=list("BCDEF"), positive=False, series_id=2),
    ]
    assays = {a: dict(eligible="0", family="A", reason="unverified") for a in "ABCDEF"}
    result = support(rows, assays)
    assert result["distribution"] == [2, 0, 0, 0, 0, 0]
    assert result["k3"] == {"no_positive_anchor": 1, "unverified": 1}
    assays["F"]["eligible"] = "1"
    with pytest.raises(ValueError):
        support(rows, assays)


def test_cross_model_contract():
    from validation import check_controls

    seal = dict(models=["B0", "B1", "B2"], regime="D1", policy="square_blend")
    record = dict(
        compound_key="a",
        regime="D1",
        policy_id="square_blend",
        p=0.2,
        disclosed="A",
        positive=False,
        selected_assays=list("BCDEF"),
    )
    rows = [dict(record, model_id=k) for k in seal["models"]]
    check_controls(rows, {"a"}, seal)
    for change in [
        dict(disclosed="G"),
        dict(model_id="B4"),
        dict(positive=True),
        dict(regime="D5"),
        dict(policy_id="other"),
        dict(p=float("nan")),
        dict(p=1.1),
    ]:
        with pytest.raises(ValueError):
            check_controls([*rows[:2], rows[-1] | change], {"a"}, seal)
