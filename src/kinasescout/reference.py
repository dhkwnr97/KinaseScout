"""Small, versioned PKIS1 inputs and a self-contained synthetic panel."""

import csv
import hashlib
import io
from dataclasses import dataclass
from pathlib import Path
from urllib.request import urlopen

import numpy as np

REVISION = "5fd3934f5789c371026fc9eece1846ff1294122b"
BASE = f"https://raw.githubusercontent.com/SpencerEricksen/informers/{REVISION}/data/"
ACTIVITY = "pkis1.csv"
DISTANCE = "compounds/pkis1_jaccard_distmat_ecfp4.csv"
STRUCTURES = "compounds/pkis1_uniq_tested.can"
HASHES = {
    ACTIVITY: "ce40626a04fc6f957a4b00d0d82874af5bbeae35d3c5ec7b4de91b6deae6a859",
    DISTANCE: "6db7116adb27ad3d30e3b79fd453f847bf224cd5356c9ccda27fe6f47664aa63",
    STRUCTURES: "76ab894b8063c77d9fe57f9a6f7241cd9b41ae0a1830c51991b57b71019c88a9",
}


@dataclass(frozen=True)
class Panel:
    version: str
    compounds: list[str]
    assays: list[str]
    hits: np.ndarray
    similarity: np.ndarray
    hashes: dict[str, str]
    structures: dict[str, str] | None = None
    activity: np.ndarray | None = None


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verified(data: bytes, key: str) -> str:
    if digest(data) != HASHES[key]:
        raise ValueError(f"Reference checksum mismatch for {key}. Use the pinned bytes.")
    return data.decode("utf-8-sig")


def fetch(folder: Path) -> None:
    """Download only the three public inputs on explicit request."""
    for key in HASHES:
        path = folder / key
        if path.exists():
            verified(path.read_bytes(), key)
            continue
        with urlopen(BASE + key, timeout=30) as response:
            data = response.read(4_000_000)
        verified(data, key)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as handle:
            handle.write(data)


def similarities(text: str, ids: list[str]) -> np.ndarray:
    rows = csv.reader(io.StringIO(text))
    columns = next(rows, [])[1:]
    body = [row for row in rows if row]
    by_id = {row[0]: row[1:] for row in body}
    if (
        len(body) != len(ids)
        or len(columns) != len(ids)
        or len(set(ids)) != len(ids)
        or set(columns) != set(ids)
        or set(by_id) != set(ids)
        or any(len(row) != len(ids) + 1 for row in body)
    ):
        raise ValueError("The distance matrix requires unique, matching compound IDs.")
    positions = {key: i for i, key in enumerate(columns)}
    distances = np.array([by_id[key] for key in ids], float)[:, [positions[key] for key in ids]]
    if (
        not np.isfinite(distances).all()
        or (distances < 0).any()
        or (distances > 1).any()
        or not np.allclose(distances, distances.T, rtol=0, atol=1e-11)
        or np.any(distances.diagonal() != 0)
    ):
        raise ValueError("Invalid Jaccard distance matrix.")
    return 1 - distances


def load(folder: Path) -> Panel:
    """Load the upstream matrix in its original compound and assay order."""
    keys = [ACTIVITY, DISTANCE]
    if (folder / STRUCTURES).exists():
        keys.append(STRUCTURES)
    files = {key: verified((folder / key).read_bytes(), key) for key in keys}
    rows = csv.reader(io.StringIO(files[ACTIVITY]), delimiter=" ", skipinitialspace=True)
    ids = next(rows)[1:]
    kept = [r for r in rows if r and "_" not in r[0]]
    assays = [r[0] for r in kept]
    values = np.array([r[1:] for r in kept], float).T
    if (
        values.shape != (366, 192)
        or len(set(assays)) != 192
        or not np.isfinite(values).all()
        or values.min() < 0
        or values.max() > 1
    ):
        raise ValueError("Unexpected PKIS1 assay panel.")
    chemicals = None
    if STRUCTURES in files:
        chemicals = {key: smi for smi, key in map(str.split, files[STRUCTURES].splitlines())}
        if set(chemicals) != set(ids):
            raise ValueError("Structure and activity IDs disagree.")
    return Panel(
        "pkis1-p0",
        ids,
        assays,
        values >= 0.90,
        similarities(files[DISTANCE], ids),
        {k: HASHES[k] for k in keys},
        chemicals,
        values,
    )


def toy() -> Panel:
    """Return a small fictional panel. Row Q is always withheld for a Q query."""
    ids = ["Q", "R1", "R2", "R3", "R4", "R5"]
    assays = [f"A{i}" for i in range(1, 11)]
    hits = np.array(
        [
            [1, 0, 0, 1, 0, 0, 0, 0, 0, 0],
            [1, 0, 1, 0, 1, 0, 0, 0, 0, 0],
            [1, 0, 1, 1, 0, 0, 1, 0, 0, 0],
            [0, 1, 0, 0, 0, 1, 1, 0, 0, 0],
            [0, 0, 0, 1, 0, 0, 0, 1, 1, 0],
            [0, 1, 0, 0, 0, 1, 0, 1, 0, 0],
        ],
        bool,
    )
    sim = np.eye(len(ids))
    sim[0, 1:] = sim[1:, 0] = [0.5, 0.4, 0.3, 0.2, 0.1]
    return Panel("toy-v1", ids, assays, hits, sim, {})
