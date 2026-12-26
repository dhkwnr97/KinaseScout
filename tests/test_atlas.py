"""Round-trip and rejection tests for the pinned local fixture reader."""

import json
from hashlib import sha256

import numpy as np
import pytest

from kinasescout.atlas import read_release


def test_release_requires_trusted_manifest_and_matching_reference(tmp_path):
    payload = tmp_path / "atlas.npz"
    np.savez(payload, targets=np.array([1, 3], dtype="<i4"), distances=[1.1, np.nan])
    info = dict(
        atlas_id="atlas-v1",
        format_version=1,
        reference_hash="ref",
        assay_order_hash=sha256(b"[1, 3]").hexdigest(),
        file_hashes={payload.name: sha256(payload.read_bytes()).hexdigest()},
        sizes={payload.name: payload.stat().st_size},
        source_scope="synthetic fixture only",
    )

    def load(**changes):
        manifest = tmp_path / "release_manifest.json"
        manifest.write_text(json.dumps(info | changes))
        return read_release(
            tmp_path,
            manifest_sha256=sha256(manifest.read_bytes()).hexdigest(),
            atlas_id="atlas-v1",
            reference_hash="ref",
        )

    targets, distances = load()
    assert targets.tolist() == [1, 3]
    np.testing.assert_allclose(distances, [1.1, np.nan], atol=1e-6, equal_nan=True)
    with pytest.raises(ValueError, match="manifest"):
        read_release(tmp_path, manifest_sha256="0" * 64, atlas_id="atlas-v1", reference_hash="ref")
    for changes in (
        dict(atlas_id="other"),
        dict(reference_hash="other"),
        dict(format_version=2),
        dict(source_scope="experimental"),
        dict(assay_order_hash=sha256(b"[3, 1]").hexdigest()),
    ):
        with pytest.raises(ValueError):
            load(**changes)
    payload.write_bytes(b"!" + payload.read_bytes()[1:])
    with pytest.raises(ValueError, match="checksum"):
        load()
