"""Domain-relative, one-based ESM pooling. Token 0 and terminal EOS are excluded."""

import numpy as np

from ..pockets import normalized


def pool(tokens, positions, length):
    idx = [p for p in positions if p is not None]
    if (
        len(tokens) != length + 2
        or not idx
        or len(set(idx)) != len(idx)
        or min(idx) < 1
        or max(idx) > length
    ):
        raise ValueError("Domain/token offset mismatch")
    return normalized(np.array([tokens[idx].mean(0), tokens[1:-1].mean(0)]))


def preflight(rows):
    from .targets import INITIAL, usable

    accepted = [r for r in rows if usable(r, False)]
    initial = len(INITIAL.intersection(r["assay_id"] for r in accepted))
    if len(accepted) < 96 or initial < 5:
        return f"Verified mask {len(accepted)}/192, initial {initial}/6. Need 96 and 5."
    return None


def positions(row, sequence):
    """Only unambiguous UniProt numbering is accepted for the embedding comparison."""
    start, end = int(row["domain_start"]), int(row["domain_end"])
    if start < 1 or end - start + 1 != len(sequence):
        raise ValueError("Inconsistent domain boundaries")
    result = []
    for aa, number in zip(row["pocket"], row["residues"].split(","), strict=True):
        if number == "-":
            result.append(None)
            continue
        if not number.isdecimal():
            raise ValueError("Resolve insertion code before pooling")
        index = int(number) - start + 1
        if not 1 <= index <= len(sequence) or sequence[index - 1] != aa:
            raise ValueError("Residue mismatch")
        result.append(index)
    return result


def cached(rows, folder, models):
    """Consume only hash-pinned, numeric last-layer token arrays, never model pickles."""
    from ..pockets import gram, shuffles
    from ..reference import digest
    from .inputs import read_table, require, sha

    reason = preflight(rows)
    if reason:
        return reason
    if folder is None:
        return "No licensed domain embeddings supplied"
    try:
        entries = read_table(folder / "domains.tsv")
        by_id = {x["assay_id"]: x for x in entries}
        require(len(by_id) == len(entries), "Repeated domain")
        ix, _ = models["pocket_onehot"]
        features = []
        for i in ix:
            row = rows[i]
            meta = by_id[row["assay_id"]]
            seq = meta["sequence"]
            require(
                meta["model"] == "biohub/esm2_t12_35M_UR50D"
                and meta["revision"] == "6fbf070e65b0b7291e7bbcd451118c216cff79d8"
                and meta["license"] == "MIT"
                and meta["sequence_sha256"] == digest(seq.encode())
                and meta["uniprot"] == row["uniprot"]
                and meta["isoform"] == row["isoform"]
                and meta["layer"] == "12"
                and meta["mode"] == "eval"
                and meta["tokenizer"]
                and len(meta["weights_sha256"]) == 64,
                "Embedding provenance mismatch",
            )
            path = folder / (meta["sequence_sha256"] + ".npy")
            require(sha(path) == meta["sha256"], "Embedding hash mismatch")
            tokens = np.load(path, allow_pickle=False)
            require(
                tokens.shape == (len(seq) + 2, 480)
                and tokens.dtype.name == meta["dtype"]
                and np.isfinite(tokens).all(),
                "Invalid last layer",
            )
            features.append(pool(tokens.astype(float), positions(row, seq), len(seq)))
        x = np.array(features)
        pocket = gram(x[:, 0])
        models["esm_domain"] = (ix, gram(x[:, 1]))
        models["esm_pocket"] = (ix, pocket)
        families = [rows[i]["family"] for i in ix]
        keys = [
            tuple(rows[i][k] for k in ("uniprot", "isoform", "construct", "mutations", "partners"))
            for i in ix
        ]
        for j, g in enumerate(shuffles(pocket, families, keys)):
            models[f"esm_perm{j:03d}"] = (ix, g)
    except (ValueError, OSError, KeyError, EOFError) as e:
        return str(e)
    return None
