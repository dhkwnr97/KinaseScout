"""End-to-end profile policy, fallback and disclosure checks."""

import csv
from dataclasses import replace

import numpy as np
import pytest

from kinasescout import reference, service
from kinasescout.evaluate import frozen_run


@pytest.fixture
def continuous(tmp_path):
    case = tmp_path / "case"
    toy = reference.toy()
    service.initialize(case, toy)
    rng = np.random.default_rng(902)
    x = rng.random((49, 10))
    x[:, 2] = x[:, 0]
    x[:, 3] = 1 - x[:, 0]
    x[:, 4] = x[:, 1]
    sim = 0.2 + 0.8 * np.eye(len(x))
    sim[0, 1:] = sim[1:, 0] = rng.uniform(0.1, 0.5, 48)
    sim[1, 0] = sim[0, 1] = 0.75
    panel = replace(
        toy,
        compounds=["Q"] + [str(i) for i in range(48)],
        similarity=sim,
        hits=x >= 0.90,
        activity=x,
    )
    return case, panel


@pytest.mark.parametrize("policy", [None, "anchor_stack", "twin"])
def test_decomposition_is_faithful_to_the_csv_and_held_out_data_are_invisible(
    tmp_path, continuous, policy
):
    if policy:
        pytest.importorskip("scipy")
    case, panel = continuous
    default = service.inspect(case, panel)
    scan = service.inspect(case, panel, policy=policy)
    if policy:
        assert scan["input_id"] != default["input_id"]
        with pytest.raises(ValueError, match="changed"):
            service.run(case, panel, tmp_path, policy=policy, expected_id=default["input_id"])
    run = service.run(case, panel, tmp_path, policy=policy, expected_id=scan["input_id"])
    method = policy or "square_blend"
    assert run["effective_policy"] == run["default_policy"] == method
    plan = run["assay_plan"]
    assert plan["batch_probability"] is None
    assert plan["training_count"] == 47
    chosen = run["selected"][method]
    assert len(chosen) == 5 and set(chosen).issubset(run["candidates"])
    assert plan["added"] == [a for a in chosen if a not in run["selected"]["square_blend"]]
    folder = tmp_path / run["run_id"]
    assert frozen_run(folder)["assay_plan"] == plan
    html = (folder / "report.html").read_text("utf-8")
    assert "Score breakdown" in html
    with (folder / "ranking.csv").open(encoding="utf-8", newline="") as f:
        scores = {
            r["assay_id"]: float(r["score"]) for r in csv.DictReader(f) if r["policy"] == method
        }
    for key in chosen:
        detail = plan["breakdown"][key]
        assert detail["baseline_score"] == pytest.approx((detail["chemical"] + detail["cohit"]) / 2)
        if policy == "anchor_stack":
            assert set(detail["observation_terms"]) == {"A1", "A2"}
            score = detail["anchor_term"] + sum(detail["observation_terms"].values())
            assert "observation" in html.lower()
        elif policy == "twin":
            score = (detail["chemical"] + detail["profile"]) / 2
            assert plan["profile_mass"] > 0
        else:
            score = detail["baseline_score"]
        assert score == pytest.approx(scores[key])
    # The entire query-linked component is excluded, even for cross-fitting.
    panel.activity[:2] = 1
    panel.hits[:2] = True
    repeat = service.run(case, panel, tmp_path, policy=policy)
    assert repeat["assay_plan"] == plan
    assert repeat["selected"] == run["selected"]


@pytest.mark.parametrize("policy", ["anchor_stack", "twin"])
def test_no_observation_and_abstention_have_explicit_reasons(tmp_path, continuous, policy):
    pytest.importorskip("scipy")
    case, panel = continuous
    with pytest.raises(ValueError, match="continuous"):
        service.inspect(case, reference.toy(), policy=policy)
    with pytest.raises(ValueError):
        service.inspect(case, panel, policy=policy, bundle=tmp_path / "unknown")
    obs = case / "observations.csv"
    obs.write_text(obs.read_text().splitlines()[0] + "\n")
    result = service.run(case, panel, tmp_path, policy=policy)
    assert result["effective_policy"] == "square_blend"
    assert result["fallback_reason"] == "no_observations"
    assert policy not in result["selected"]
    panel.similarity[0, 1:] = panel.similarity[1:, 0] = 0
    result = service.run(case, panel, tmp_path, policy=policy)
    assert result["fallback_reason"] == "insufficient_support"
    assert not result["assay_plan"]["breakdown"]
    assert not any(result["selected"].values())


def test_run_records_scipy_version_and_guard_for_constant_disclosures(continuous, tmp_path):
    scipy = pytest.importorskip("scipy")
    case, panel = continuous
    panel.activity[:, :2] = 0.2
    panel.hits[:, :2] = False
    for policy in ("twin", "anchor_stack"):
        run = service.run(case, panel, tmp_path, policy=policy)
        assert run["versions"]["scipy"] == scipy.__version__
        assert run["fallback_reason"] == "constant_disclosures"
        assert run["effective_policy"] == "square_blend"
