import numpy as np
import pytest


def test_network():
    torch = pytest.importorskip("torch")
    pytest.importorskip("rdkit")
    from kinasescout.research.graph import Fingerprint, Graph, encode, fit

    torch.manual_seed(11)
    torch.set_num_threads(1)
    x = encode(["CCO", "CCN", "c1ccccc1", "CC=O", "CC(=O)O", "ClCCl"])
    targets = np.arange(12, dtype=float).reshape(6, 2)
    targets[3, 0] = np.nan
    for model in (Graph(), Fingerprint()):
        before = model(x[:2]).detach().clone()
        assert before.shape == (2, 128)
        fit(model, x, targets, np.arange(4), np.arange(4, 6), epochs=2)
        assert not torch.equal(before, model(x[:2]))


def test_cache(tmp_path, monkeypatch):
    from urllib.error import HTTPError

    from kinasescout.research import targets

    attempts = []

    def fail(url, timeout):
        attempts.append(timeout)
        raise HTTPError(url, 429, "slow", {}, None)

    monkeypatch.setattr(targets, "urlopen", fail)
    monkeypatch.setattr(targets.time, "sleep", lambda n: None)
    assert targets.klifs(["P53350"], tmp_path, True)[0] == [] and len(attempts) == 3
    assert targets.klifs(["P53350"], tmp_path, False)[0] == [] and len(attempts) == 3


def test_shuffled_review(tmp_path):
    from kinasescout.research.inputs import table
    from kinasescout.research.targets import FIELDS, reviewed

    dataset = tmp_path / "data.tsv"
    row = dict.fromkeys(FIELDS, "known")
    row.update(
        assay_id="A",
        taxon="9606",
        uniprot="P53350",
        mapping_status="verified",
        pocket="A" * 85,
        residues=",".join(map(str, range(1, 86))),
        evidence_url="https://example.org",
        domain_start="1",
        domain_end="300",
        resolution="2",
        ligand_check="no_ligand",
    )
    rows = [
        dict(row, pdb_id="2ABC"),
        dict(row, pdb_id="1ABC"),
        dict(row, pdb_id="3ABC", resolution="1", ligand_check="unknown"),
    ]
    for records in [rows, rows[::-1]]:
        table(dataset, records)
        assert reviewed(dataset, {"A": row})["A"]["pdb_id"] == "1ABC"


def test_corrupt_cache(tmp_path):
    from kinasescout.research.inputs import receipt, verify

    (tmp_path / "data").write_text("abc")
    receipt(tmp_path, {}, ["data"])
    (tmp_path / "data").write_text("changed")
    with pytest.raises(ValueError):
        verify(tmp_path)


def test_domain_offset():
    from kinasescout.research.esm import positions

    r = dict(
        domain_start="10",
        domain_end="110",
        pocket="A" * 84 + "-",
        residues=",".join([str(i) for i in range(10, 94)] + ["-"]),
    )
    assert positions(r, "A" * 101)[0] == 1
    with pytest.raises(ValueError):
        positions(r, "C" * 101)
    r["residues"] = "10A," + r["residues"].split(",", 1)[1]
    with pytest.raises(ValueError):
        positions(r, "A" * 101)


def test_scaffolds():
    from kinasescout.research.gnn import split

    tags = [str(i // 2) for i in range(200)]
    train, val, cols = split(tags, np.tile(np.arange(200)[:, None], (1, 10)))
    assert len(train) == 180 and len(val) == 20 and len(cols) == 10
    assert not set(np.array(tags)[train]) & set(np.array(tags)[val])
    with pytest.raises(ValueError):
        split(tags, np.ones((200, 10)))


def test_blocklist():
    pytest.importorskip("rdkit")
    from kinasescout.research.curation import Chemistry

    chem = Chemistry(["CCO", "c1ccccc1O"])
    assert chem.reject("OCC")[0] == "connectivity"
    assert chem.reject("c1ccccc1N")[0] == "scaffold"
    assert chem.reject("CC#N")[0] is None
    with pytest.raises(ValueError):
        chem.reject("CCO.CCN")


def test_cached_esm(tmp_path):
    from kinasescout.reference import digest
    from kinasescout.research import esm
    from kinasescout.research.inputs import sha, table

    seq = "A" * 88
    hash_ = digest(seq.encode())
    file = tmp_path / (hash_ + ".npy")
    np.save(file, np.ones((90, 480)))
    names = ["PLK1", "PYK2", "CLK2", "ERBB4", "KIT"] + [f"x{i}" for i in range(91)]
    rows = [
        dict(
            assay_id=k,
            uniprot=k,
            isoform="1",
            mapping_status="verified",
            family=k,
            pocket="A" * 85,
            residues=",".join(map(str, range(1, 86))),
            domain_start=1,
            domain_end=88,
            construct="demo",
            mutations="none",
            partners="none",
        )
        for k in names
    ]
    table(
        tmp_path / "domains.tsv",
        [
            dict(
                assay_id=k,
                uniprot=k,
                isoform="1",
                sequence=seq,
                sequence_sha256=hash_,
                sha256=sha(file),
                model="biohub/esm2_t12_35M_UR50D",
                revision="6fbf070e65b0b7291e7bbcd451118c216cff79d8",
                license="MIT",
                tokenizer="test",
                weights_sha256="0" * 64,
                layer=12,
                mode="eval",
                dtype="float64",
            )
            for k in names
        ],
    )
    models = {"pocket_onehot": (np.arange(len(rows)), np.ones((96, 96)))}
    assert esm.cached(rows, tmp_path, models) is None
    assert "esm_pocket" in models and "esm_domain" in models


def test_pilot_controls():
    torch = pytest.importorskip("torch")
    pytest.importorskip("rdkit")
    from kinasescout.research.graph import Pilot

    torch.set_num_threads(1)
    smiles = ["CCO", "CCN", "c1ccccc1", "CC=O", "CC(=O)O", "ClCCl"]
    y = np.arange(12, dtype=float).reshape(6, 2)
    pilot = Pilot((smiles, y, np.arange(4), np.arange(4, 6), smiles), epochs=1)
    scores = pilot.predict(
        np.arange(4), np.arange(4, 6), np.array(["A", "A", "A", "B"]), y[:4] / 12
    )
    assert len(scores) == 5 and all(
        x.shape == (2, 2) and np.isfinite(x).all() for x in scores.values()
    )
