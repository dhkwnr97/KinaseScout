"""Pretraining gates, masked objective and frozen-feature readout."""

import numpy as np

from ..residuals import solve


def masked_loss(target, prediction):
    if not np.isfinite(prediction[np.isfinite(target)]).all():
        raise ValueError("Nonfinite model output")
    keep = np.isfinite(target).any(0)
    if not keep.any():
        raise ValueError("No observed targets")
    return np.nanmean((target[:, keep] - prediction[:, keep]) ** 2, axis=0).mean()


def ridge(train, test, z):
    scale = train.std(0)
    keep = scale > 0
    x = (train[:, keep] - train[:, keep].mean(0)) / scale[keep]
    q = (test[:, keep] - train[:, keep].mean(0)) / scale[keep]
    center = z.mean(0)
    return np.clip(
        center + q @ x.T @ solve(x @ x.T + len(x) * 0.01 * np.eye(len(x)), z - center), 0, 1
    )


def preflight(external):
    data = external.get("kinase200.csv.gz", {})
    if data.get("status") != "audited":
        return "Missing verified kinase200"
    kir = external.get("kirhub", {})
    if kir.get("structures") != 92:
        return kir.get("reason", "Missing complete KiRHub structure blocklist")
    return "No approved source and assay-level overlap clearance"


def split(scaffolds, targets):
    """One row per distinct curated parent. Caller replaces empty scaffolds by connectivity."""
    from hashlib import sha256

    if len(targets) != len(scaffolds) or not all(scaffolds):
        raise ValueError("Missing scaffold key")
    ids = sorted(set(scaffolds), key=lambda k: sha256(k.encode()).digest())
    mask = np.isin(scaffolds, ids[: 9 * len(ids) // 10])
    train, val = np.flatnonzero(mask), np.flatnonzero(~mask)
    keep = (np.isfinite(targets[train]).sum(0) >= 100) & (np.isfinite(targets[val]).sum(0) >= 20)
    cols = np.flatnonzero(keep)
    cols = cols[np.nanstd(targets[train][:, cols], axis=0) > 0]
    if len(cols) < 10:
        raise ValueError("Fewer than ten qualified tasks")
    return train, val, cols
