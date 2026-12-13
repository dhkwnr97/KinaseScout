"""PSD kernels over aligned, equally indexed binding-site features."""

import hashlib

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"


def normalized(x):
    norm = np.linalg.norm(x, axis=1, keepdims=True)
    if not np.isfinite(norm).all() or not norm.all():
        raise ValueError("Invalid feature norm")
    return x / norm


def gram(x):
    f = normalized(np.asarray(x, float))
    g = f @ f.T
    if (
        not np.allclose(g, g.T)
        or not np.allclose(g.diagonal(), 1)
        or np.linalg.eigvalsh(g).min() < -1e-8
    ):
        raise ValueError("Invalid pocket Gram")
    return g


def kernels(sequences, families):
    if (
        not sequences
        or len(sequences) != len(families)
        or any(len(s) != 85 or sum(c in AA for c in s) < 68 for s in sequences)
    ):
        raise ValueError("Insufficient aligned residues")
    ids = np.array([[AA.find(c) for c in s] for s in sequences])
    n = len(ids)

    def encode(code):
        zero = np.zeros((1, len(AA)))
        return gram(np.vstack((code, zero))[ids].reshape(n, -1))

    k = dict(
        onehot=encode(np.eye(20)),
        mask=gram(ids >= 0),
        identity=np.eye(n),
        family=np.equal.outer(families, families).astype(float),
    )
    try:
        from Bio.Align import substitution_matrices
    except ImportError:
        return k
    matrix = substitution_matrices.load("BLOSUM62")
    k["blosum"] = encode(normalized(np.array([[matrix[a, b] for b in AA] for a in AA])))
    return k


def shuffles(g, families, constructs, attempts=5000):
    rng = np.random.default_rng(np.random.SeedSequence([20261212, 1]))
    blocks = {}
    for i, (family, key) in enumerate(zip(families, constructs, strict=True)):
        blocks.setdefault(family, {}).setdefault(key, []).append(i)

    def fingerprint(x):
        return hashlib.sha256(x.round(10).tobytes()).digest()

    seen = {fingerprint(g)}
    if all(len(b) == 1 for b in blocks.values()):
        return
    for _ in range(attempts):
        ix = np.arange(len(g))
        for block in blocks.values():
            groups = list(block.values())
            if len(groups) < 2:
                continue
            for source, dest in zip(groups, rng.permutation(len(groups)), strict=True):
                ix[source] = groups[dest][0]
        new = g[np.ix_(ix, ix)]
        key = fingerprint(new)
        if key in seen:
            continue
        yield new
        seen.add(key)
        if len(seen) == 200:
            return
