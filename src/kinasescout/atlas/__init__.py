"""Read the numeric Phase 01 fixture format offline."""

import json
from hashlib import sha256
from io import BytesIO
from pathlib import Path

import numpy as np


def read_release(
    folder: str | Path, *, manifest_sha256: str, atlas_id: str, reference_hash: str
) -> tuple[np.ndarray, np.ndarray]:
    """Open a fixture with an independently pinned manifest digest and reference.

    This format contains synthetic two-point distances only. It cannot authorize
    structural inference. Hash and parse the same bytes even during replacement.
    """
    root = Path(folder)
    raw = (root / "release_manifest.json").read_bytes()
    if sha256(raw).hexdigest() != manifest_sha256:
        raise ValueError("Untrusted atlas manifest")
    info = json.loads(raw)
    if (
        not isinstance(info, dict)
        or type(info.get("format_version")) is not int
        or info["format_version"] != 1
        or info.get("atlas_id") != atlas_id
        or info.get("reference_hash") != reference_hash
        or info.get("source_scope") != "synthetic fixture only"
    ):
        raise ValueError("Incompatible atlas manifest")
    payload = (root / "atlas.npz").read_bytes()
    if info.get("sizes") != {"atlas.npz": len(payload)} or info.get("file_hashes") != {
        "atlas.npz": sha256(payload).hexdigest()
    }:
        raise ValueError("Atlas size or checksum mismatch")
    targets, distances = read_atlas(BytesIO(payload))
    order = json.dumps(targets.tolist()).encode()
    if sha256(order).hexdigest() != info.get("assay_order_hash"):
        raise ValueError("Atlas target order mismatch")
    return targets, distances


def read_atlas(path: str | Path | BytesIO) -> tuple[np.ndarray, np.ndarray]:
    """Read a trusted array file. NaN denotes a missing distance in angstroms."""
    with np.load(path, allow_pickle=False) as data:
        if sorted(data.files) != ["distances", "targets"]:
            raise ValueError("unexpected atlas arrays")
        targets, distances = data["targets"], data["distances"]
    if (
        targets.ndim != 1
        or not targets.size
        or distances.shape != targets.shape
        or targets.dtype.kind not in "iu"
        or distances.dtype.kind != "f"
        or np.any(targets <= 0)
        or np.any(targets[1:] <= targets[:-1])
        or np.any(distances < 0)
        or np.any(np.isinf(distances))
    ):
        raise ValueError("invalid atlas arrays")
    return targets, distances
