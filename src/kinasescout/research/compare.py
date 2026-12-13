"""Separated evaluation of frozen predictions, paired at the molecule level."""

import json
import platform
import shutil
import subprocess
import sys
import time
import uuid
from collections import defaultdict
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np

from .. import reference
from . import esm, gnn
from .gates import decide, effects
from .inputs import (
    REF,
    pinned,
    protocol,
    read_table,
    receipt,
    require,
    save,
    sha,
    table,
    token,
    verify,
)
from .replay import designs, generate


def score(panel, out, hashes, expected):
    require(all(sha(out / name) == h for name, h in hashes.items()), "Frozen predictions changed")
    folds = {}
    with (out / "folds.jsonl").open(encoding="utf8") as f:
        for line in f:
            fold = json.loads(line)
            folds[fold["split"], fold["fold"]] = fold
    compounds = {c: i for i, c in enumerate(panel.compounds)}
    assay = {a: i for i, a in enumerate(panel.assays)}
    pairs = []
    grouped = defaultdict(lambda: defaultdict(list))
    null = defaultdict(lambda: defaultdict(int))
    with (out / "predictions.jsonl").open(encoding="utf8") as f:
        for line in f:
            row = json.loads(line)
            split, group, c, name = (row[k] for k in ("split", "fold", "compound", "policy"))
            fold = folds[split, group]
            require(
                c in fold["test"]
                and len(set(row["picks"])) == 5
                and set(row["picks"]) <= set(fold["candidates"]),
                "Prediction outside held-out mask",
            )
            cut = {"supplied80": 0.8, "morgan80": 0.8, "supplied95": 0.95, "morgan95": 0.95}.get(
                split, 0.9
            )
            y = panel.activity[compounds[c]] >= cut
            positives = int(y[[assay[a] for a in row["picks"]]].sum())
            hit = int(positives > 0)
            if "_perm" in name:
                null[split][name] += hit
                continue
            if name == "square_blend":
                baseline = hit
                picks = set(row["picks"])
                eligible = int(y[[assay[a] for a in fold["candidates"]]].any())
            rec = dict(
                split=split,
                fold=group,
                compound=c,
                policy=name,
                B=eligible,
                H0=baseline,
                H=hit,
                d=hit - baseline,
                positives=positives,
                shared=len(picks.intersection(row["picks"])),
                initial=int(row["initial_positive"]),
                nearest=row["nearest"],
                mapped=row["mapped_observed"],
                fallback=row["fallback"],
            )
            pairs.append(rec)
            grouped[split][name].append(rec)
    table(out / "paired.tsv", pairs)
    summary = {}
    observed = []
    for split, methods in grouped.items():
        ref = methods["square_blend"]
        base = [r["H"] for r in ref]
        groups = [r["fold"] for r in ref]
        eligible = sum(r["B"] for r in ref)
        n = len(base)
        require(len(set(r["compound"] for r in ref)) == n, "Duplicate test row")
        result = summary[split] = dict(
            n=n, eligible=eligible, groups=len(set(groups)), methods={}, permutations={}
        )
        if split in ("supplied90", "morgan90"):
            for g in sorted(set(groups)):
                rows = [r for r in ref if r["fold"] == g]
                observed.append(
                    [
                        split[:-2],
                        g,
                        len(rows),
                        ",".join(folds[split, g]["observed"]),
                        sum(r["initial"] for r in rows),
                        sum(r["B"] for r in rows),
                        sum(r["H"] for r in rows),
                        sum(r["H"] * r["initial"] for r in rows),
                        sum(r["nearest"] >= 0.6 for r in rows),
                    ]
                )
            for kind in ("proxy", "pocket", "esm"):
                totals = [v for k, v in sorted(null[split].items()) if k.startswith(kind)]
                if totals:
                    result["permutations"][kind] = dict(
                        count=len(totals),
                        success=totals,
                        q95=int(np.quantile(totals, 0.95, method="higher")),
                    )
        for key, rows in methods.items():
            require(
                [r["compound"] for r in ref] == [r["compound"] for r in rows],
                "Misaligned predictions",
            )
            hits = [r["H"] for r in rows]
            item = result["methods"][key] = dict(
                success=sum(hits),
                hit_at_5=sum(hits) / eligible if eligible else None,
                positive_tests=sum(r["positives"] for r in rows),
                overlap=sum(r["shared"] for r in rows) / (5 * n),
                fallbacks=sum(bool(r["fallback"]) for r in rows),
            )
            if split not in ("supplied90", "morgan90"):
                item.update(net=sum(hits) - sum(base))
                continue
            item.update(effects(base, hits, groups))
            if key == "gnn":
                for comparator in ("random_graph", "direct_graph", "morgan_ridge", "fp_mlp"):
                    item["vs_" + comparator] = effects(
                        [r["H"] for r in methods[comparator]], hits, groups
                    )
            if key == "esm_pocket":
                for other_key in ("pocket_onehot", "esm_domain"):
                    item["vs_" + other_key] = effects(
                        [r["H"] for r in methods[other_key]], hits, groups
                    )
            if key == "greedy":
                item["vs_marginal"] = effects([r["H"] for r in methods["marginal"]], hits, groups)
            other = grouped["morgan90" if split == "supplied90" else "supplied90"]["square_blend"]
            distant = {r["compound"] for r in other if r["nearest"] < 0.6}
            strata = defaultdict(list)
            for r in rows:
                for label in (
                    r["fold"],
                    "initial_" + str(r["initial"]),
                    "mapped_" + str(r["mapped"]),
                    "low" if r["nearest"] < 0.6 else "high",
                ):
                    strata[label].append(r)
                if r["nearest"] < 0.6 and r["compound"] in distant:
                    strata["both_low"].append(r)
            item["strata"] = {
                k: dict(
                    n=len(v),
                    success=sum(r["H"] for r in v),
                    wins=sum(r["d"] > 0 for r in v),
                    losses=sum(r["d"] < 0 for r in v),
                    rescuable=sum(r["B"] - r["H0"] for r in v),
                )
                for k, v in strata.items()
            }
    for split, (old, new, eligible) in {
        "sup60": (70, 90, 131),
        "mg60": (70, 90, 133),
        "sup50": (48, 65, 133),
        "union60": (71, 91, 133),
    }.items():
        result = summary[split]
        require(
            (
                result["methods"]["blend"]["success"],
                result["methods"]["square_blend"]["success"],
                result["eligible"],
            )
            == (old, new, eligible),
            f"Regression drift {split}",
        )
    if observed:
        require(len(observed) == len(expected) == 62, "Incomplete folds")
        for row, baseline_row in zip(observed, expected, strict=True):
            require(list(map(str, row)) == list(baseline_row.values()), f"Baseline drift {row}")
        table(
            out / "baseline_observed.tsv",
            [dict(zip(expected[0], r, strict=True)) for r in observed],
        )
    return summary


def environment(root):
    def git(*args):
        try:
            return subprocess.check_output(
                ["git", *args], cwd=root, text=True, stderr=subprocess.DEVNULL
            ).strip()
        except (OSError, subprocess.CalledProcessError):
            return None

    versions = {}
    for lib in ["kinasescout", "numpy", "rdkit", "biopython", "openpyxl", "torch", "transformers"]:
        try:
            versions[lib] = version(lib)
        except PackageNotFoundError:
            pass
    src = Path(__file__).parents[1]
    return dict(
        commit=git("rev-parse", "HEAD"),
        dirty=bool(git("status", "--porcelain")),
        versions=versions,
        python=sys.version,
        system=platform.platform(),
        device=platform.processor(),
        code=token({str(f.relative_to(src)): sha(f) for f in src.rglob("*.py")}),
    )


def peak():
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class Counters(ctypes.Structure):
            _fields_ = [
                ("cb", wintypes.DWORD),
                ("faults", wintypes.DWORD),
                ("peak", ctypes.c_size_t),
                ("other", ctypes.c_size_t * 7),
            ]

        stats = Counters()
        if ctypes.windll.psapi.GetProcessMemoryInfo(
            ctypes.c_void_p(-1), ctypes.byref(stats), ctypes.sizeof(stats)
        ):
            return stats.peak
        return None
    import resource

    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (
        1 if sys.platform == "darwin" else 1024
    )


def study(
    audit,
    targets,
    config,
    out,
    modules,
    proxy=False,
    reason="Initial locked replay",
    esm_cache=None,
    gnn_curation=None,
):
    start = time.monotonic()
    settings = protocol(config)
    require(set(modules) <= {"core", "esm", "gnn", "batch"} and modules, "Invalid modules")
    a, t = verify(audit), verify(targets)
    require(
        t["audit"] == sha(audit / "manifest.json")
        and settings == protocol(audit / "protocol.json"),
        "Audit mismatch",
    )
    root = Path(a["root"])
    panel = reference.load(root / REF)
    require(a["order"] == panel.assays and a["reference"] == panel.hashes, "Reference mismatch")
    rows = read_table(targets / "mapping.tsv")
    require([r["assay_id"] for r in rows] == panel.assays, "Target order mismatch")
    clean = a["primary"].get("groups", {})
    expected = (
        pinned(
            config.parent / "baseline_folds.tsv",
            "cf24110f0007eead752e71cf8f4c74003b845fff17336c0d1c320d87cbefbf62",
        )
        if clean
        else []
    )
    models = designs(rows, proxy) if "core" in modules or "esm" in modules else {}
    optional = {}
    if "esm" in modules:
        optional["esm"] = esm.cached(rows, esm_cache, models)
    if "gnn" in modules and not gnn_curation:
        optional["gnn"] = gnn.preflight(a["external"])
    curation = {}
    if "gnn" in modules and gnn_curation:
        for name in ["kirhub.tsv", "assays.tsv"]:
            file = gnn_curation / name
            if file.is_file():
                curation[name] = sha(file)
        if len(curation) != 2 or not clean:
            optional["gnn"] = "Missing reviewed crosswalk, provenance or primary split"
    out.mkdir(parents=True)
    save(out / "protocol.json", settings)
    shutil.copyfile(targets / "mapping.tsv", out / "mapping.tsv")
    shutil.copyfile(audit / "exclusions.tsv", out / "exclusions.tsv")
    save(
        out / "inputs.json",
        dict(primary=a["primary"], reference=panel.hashes, external=a["external"], targets=t),
    )
    initial = dict(
        id=uuid.uuid4().hex,
        reason=reason,
        started=datetime.now(UTC).isoformat(),
        environment=environment(root),
        protocol=token(settings),
        modules=modules,
        models=["square_blend", "blend", "krr_square", "empirical_all", *models]
        + (["marginal", "greedy"] if "batch" in modules else [])
        + (
            ["gnn", "direct_graph", "random_graph", "morgan_ridge", "fp_mlp"]
            if "gnn" in modules
            else []
        ),
        mapping_sha256=sha(out / "mapping.tsv"),
        baseline_sha256=token(expected),
        esm_manifest=sha(esm_cache / "domains.tsv")
        if esm_cache and "esm_pocket" in models
        else None,
        optional=optional.copy(),
        curation=curation,
        inputs=sha(out / "inputs.json"),
        proxy=proxy,
        seed=20261212,
    )
    save(out / "preregistered.json", initial)
    try:
        pilot = None
        if "gnn" in modules and "gnn" not in optional:
            try:
                from .curation import curate

                prepared = curate(root, panel, a["external"], gnn_curation, out)
                from .graph import Pilot, torch

                pilot = Pilot(prepared, "cuda" if torch.cuda.is_available() else "cpu")
                save(out / "gnn_validation.json", pilot.losses)
            except (OSError, ValueError, KeyError, ImportError, RuntimeError) as e:
                optional["gnn"] = "budget exceeded" if isinstance(e, TimeoutError) else str(e)
        try:
            generate(panel, clean, models, "batch" in modules, out, token(initial), pilot)
        except (TimeoutError, RuntimeError, ValueError) as e:
            if pilot is None:
                raise
            optional["gnn"] = "budget exceeded" if isinstance(e, TimeoutError) else str(e)
            generate(panel, clean, models, "batch" in modules, out, token(initial))
        frozen = {k: sha(out / k) for k in ["predictions.jsonl", "folds.jsonl"]}
        save(out / "frozen.json", frozen)
        result = score(panel, out, frozen, expected)
    except (ValueError, np.linalg.LinAlgError) as err:
        save(out / "invalid.json", dict(status="invalid", reason=str(err)))
        raise
    save(out / "summary.json", result)
    decisions = decide(result, modules, optional)
    table(out / "decisions.tsv", decisions)
    if "supplied90" in result:
        require(
            result["supplied90"]["methods"]["square_blend"]["success"] == 43
            and result["morgan90"]["methods"]["square_blend"]["success"] == 41,
            "Baseline totals changed",
        )
    seconds = time.monotonic() - start
    lines = [
        "# PKIS1 development study",
        "",
        f"Run {initial['id']} · {seconds:.1f} s on CPU",
        "",
        "The operating defaults remain square_blend and binary blend. KiRHub outcomes are sealed. Proxy results use canonical sequences without construct verification. Fixed-prediction intervals omit retraining and selection uncertainty.",
        "",
        "| Split | Policy | Hits / n | Wins | Losses | Net | Macro pp | Paired 95% interval (pp) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for split in ("supplied90", "morgan90"):
        for key, m in result.get(split, {}).get("methods", {}).items():
            lines.append(
                f"| {split} | {key} | {m['success']} / 323 | {m['wins']} | {m['losses']} | {m['net']} | {m['macro_pp']:.2f} | {m['ci95'][0]:.2f} to {m['ci95'][1]:.2f} |"
            )
    lines.extend(
        [
            "",
            "See decisions.tsv for eligibility, summary.json for stratified and placebo results, and docs/v0.3/RESULTS.md for reproduction.",
        ]
    )
    (out / "report.md").write_text("\n".join(lines) + "\n", encoding="utf8")
    return receipt(
        out,
        dict(**initial, elapsed_s=seconds, peak_bytes=peak(), frozen=frozen, decisions=decisions),
        [p.name for p in out.iterdir()],
    )
