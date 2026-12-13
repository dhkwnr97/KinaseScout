import json
from pathlib import Path

import pytest

from kinasescout import reference, service
from kinasescout.reference import digest


def test_explanation(tmp_path):
    from kinasescout.afk import explain

    panel = reference.toy()
    case = tmp_path / "case"
    service.initialize(case, panel)
    result = service.run(case, panel, tmp_path)
    run = tmp_path / result["run_id"]
    files = {p.name: digest(p.read_bytes()) for p in run.iterdir()}
    assert explain(run, None, None, tmp_path / "none")["status"] == "not_requested"
    sites = tmp_path / "sites.csv"
    afk = tmp_path / "afk.csv"
    mapping = tmp_path / "kinases.csv"
    mapping.write_text(
        "assay_id,taxon,kinase_accession,kinase_isoform,mapping_status,evidence_url\nA3,9606,X,1,verified,https://example.org/id\nA4,9606,Y,1,verified,https://example.org/id\n"
    )
    header = "taxon,substrate_accession,isoform,sequence_sha256,residue,position_1based"
    row = f"9606,P,1,{digest(b'ASTY')},S,2"
    sites.write_text(header + ",sequence\n" + row + ",ASTY\n")
    ah = (
        header
        + ",kinase_accession,kinase_isoform,rank,pair_score,site_trust,list_scope,source_url,release,license\n"
    )
    line = row + ",X,1,1,0.3,4,top_k,https://example.org/a,v1,CC BY-NC 4.0\n"
    afk.write_text(ah + line)

    def statuses(i):
        return {
            r["assay_id"]: r["status"]
            for r in explain(run, sites, afk, tmp_path / str(i), mapping)["results"]
        }

    assert statuses(0)["A3"] == "matched"
    assert statuses(1)["A4"] == "not_listed"
    afk.write_text(ah + line + line.replace("0.3", "0.4"))
    assert statuses(2)["A3"] == "ambiguous"
    afk.write_text(ah + line.replace("CC BY-NC 4.0", ""))
    assert statuses(3)["A3"] == "missing_source"
    for i, (edit, status) in enumerate([("Y,4", "unsupported"), ("S,3", "ambiguous")], 4):
        sites.write_text(header + ",sequence\n" + row.replace("S,2", edit) + ",ASTY\n")
        assert statuses(i)["A3"] == status
    afk.unlink()
    assert files == {p.name: digest(p.read_bytes()) for p in run.iterdir()}
    assert service.run(case, panel, tmp_path)["selected"] == result["selected"]


def test_pack(tmp_path):
    from kinasescout.plugin import build

    dest = tmp_path / "dist"
    build(tmp_path / "cases", tmp_path / "runs", dest, None)
    for p in [".agents/plugins/marketplace.json", ".claude-plugin/marketplace.json"]:
        assert json.loads((dest / p).read_text())["plugins"][0]["name"] == "kinasescout"
    assert list(dest.rglob("SKILL.md"))
    assert not list(dest.rglob("*.csv"))
    with pytest.raises(FileExistsError):
        build(tmp_path / "cases", tmp_path / "runs", dest, None)


def test_policy(tmp_path):
    p = reference.toy()
    service.initialize(tmp_path / "c", p)
    with pytest.raises(ValueError):
        service.inspect(tmp_path / "c", p, policy="proxy_onehot")
    with pytest.raises(ValueError):
        service.inspect(tmp_path / "c", p, bundle=Path("unknown"))
    a = service.inspect(tmp_path / "c", p, policy="blend")
    assert (
        service.run(tmp_path / "c", p, tmp_path, policy="blend", expected_id=a["input_id"])[
            "effective_policy"
        ]
        == "blend"
    )


def test_bundle_and_fallback(tmp_path, monkeypatch):
    from dataclasses import replace

    from kinasescout import bundle

    p = reference.toy()
    p = replace(p, activity=p.hits.astype(float))
    folder = tmp_path / "case"
    service.initialize(folder, p)
    data = dict(
        assays=p.assays,
        reference={},
        space="supplied",
        decision="passed_internal",
        mapping_sha256="1",
        model_sha256="1",
        training_sha256="1",
        pockets={"A1": "A" * 85, "A3": "C" * 85},
    )
    file = tmp_path / "bundle"
    file.write_text(json.dumps(data))
    monkeypatch.setattr(bundle, "APPROVED", {digest(file.read_bytes())})
    opt = dict(bundle=file, policy="pocket_onehot")
    inspected = service.inspect(folder, p, **opt)
    assert inspected["input_id"] != service.inspect(folder, p)["input_id"]
    result = service.run(folder, p, tmp_path, expected_id=inspected["input_id"], **opt)
    assert result["effective_policy"] == "pocket_onehot"
    obs = folder / "observations.csv"
    obs.write_text(obs.read_text().splitlines()[0] + "\n")
    fallback = service.run(folder, p, tmp_path, **opt)
    assert (
        fallback["effective_policy"] == "square_blend"
        and fallback["fallback_reason"] == "no_observations"
    )
    file.write_text("{}")
    with pytest.raises(ValueError):
        service.run(folder, p, tmp_path, **opt)


def test_simulated_link_without_os_privileges(monkeypatch, tmp_path):
    panel = reference.toy()
    case = tmp_path / "case"
    service.initialize(case, panel)
    real = Path.is_symlink
    monkeypatch.setattr(Path, "is_symlink", lambda path: path == case / "config.json" or real(path))
    with pytest.raises(ValueError, match="unsafe"):
        service.inspect(case, panel)


def test_registered_annotation_names(tmp_path):
    from kinasescout.connector import register

    for name in ("valid", "not valid", "malformed"):
        folder = tmp_path / "_annotations" / name
        folder.mkdir(parents=True)
        for file in ("afk.csv", "sites.csv", "kinases.csv"):
            if file != "afk.csv" or name != "malformed":
                (folder / file).write_text("synthetic")
    assert set(register(tmp_path.resolve())) == {"valid"}


def test_skill_parity():
    source = Path("src/kinasescout/SKILL.md")
    assert source.read_text(encoding="utf8") == Path("skills/kinasescout/SKILL.md").read_text(
        encoding="utf8"
    )
