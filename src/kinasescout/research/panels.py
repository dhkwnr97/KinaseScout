"""Load complete, locally curated matrices for retrospective sensitivity analyses."""

import csv
import io
import re

import numpy as np

from ..reference import Panel, digest


def load_panel(folder, name):
    """Load four files with common positional axes and preserve opaque IDs."""
    if not re.fullmatch("[A-Za-z0-9_-]+", name):
        raise ValueError("Invalid panel name.")
    files = {
        suffix: (folder / f"{name}_{suffix}").read_bytes()
        for suffix in ("rows.csv", "cols.csv", "X.npy", "S.npy")
    }

    def labels(key, column):
        reader = csv.DictReader(io.StringIO(files[key].decode("utf-8-sig")), strict=True)
        return [(r[column] or "").strip() for r in reader]

    rows = labels("rows.csv", "row")
    groups = labels("rows.csv", "group")
    cols = labels("cols.csv", "col")
    x, s = (np.load(io.BytesIO(files[k]), allow_pickle=False) for k in ("X.npy", "S.npy"))
    if (
        not all(rows + groups + cols)
        or len(set(rows)) != len(rows)
        or len(set(cols)) != len(cols)
        or x.shape != (len(rows), len(cols))
        or s.shape != (len(rows), len(rows))
        or any(a.dtype.kind not in "fiu" or not ((0 <= a) & (a <= 1)).all() for a in (x, s))
        or not np.allclose(s, s.T, atol=1e-11, rtol=0)
        or not np.all(s.diagonal() == 1)
        or not np.any(np.triu(s, 1) > 0)
    ):
        raise ValueError("Expected aligned, complete fractions and a chemical similarity matrix.")
    hashes = {key: digest(data) for key, data in files.items()}
    activity = x.astype(float)
    if x.dtype.kind == "f" and x.dtype.itemsize < activity.dtype.itemsize:
        # Preserve equality at the threshold in the source precision, without a tolerance.
        activity[x == x.dtype.type(0.90)] = 0.90
    panel = Panel(name, rows, cols, activity >= 0.90, s.astype(float), hashes, activity=activity)
    return panel, groups
