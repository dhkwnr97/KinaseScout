"""Test extracted desktop plugins in isolated directories."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile

for host in ("ChatGPT", "Claude"):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        with ZipFile(f"dist/KinaseScout-{host}-0.6.1.zip") as z:
            manifest = "plugin.json" if host == "ChatGPT" else ".claude-plugin/plugin.json"
            assert json.loads(z.read(manifest))["version"] == "0.6.1"
            assert all(
                not name.lower().endswith(".pdf") and b"%PDF-" not in z.read(name)
                for name in z.namelist()
            )
            z.extractall(root)
        entry = root / "skills/kinasescout-portable/scripts/run.py"

        def run(*args, entry=entry, root=root):
            return subprocess.run(
                [sys.executable, "-I", str(entry), *args],
                cwd=root,
                capture_output=True,
                text=True,
                check=True,
            )

        demo = json.loads(run("pkis-demo", "--out", "demo").stdout)
        assert len(demo["selected"]) == 5
        assert Path(demo["report"]).is_file()
        run(
            "--smiles",
            "Cc1c(Cn2ccn3c2cc(nc3=O)N2CCOCC2)cccc1C(F)(F)F",
            "--panels",
            "pkis2",
            "kirhub",
            "--budget",
            "3",
            "--out",
            "results",
        )
        result = json.loads((root / "results/report.json").read_bytes())
        assert len(result["panels"]) == 2 and len(result["evidence"]) == 5
        assert all(len(p["ranking"]) == 3 for p in result["panels"])
        assert all((root / "results" / name).is_file() for name in ("report.html", "ranking.csv"))
        sample = next(
            line.split()[0]
            for line in (entry.parent / "reference/compounds/pkis1_uniq_tested.can")
            .read_text()
            .splitlines()
            if line.split()[-1] == "11959682"
        )
        default = json.loads(run("--reference-id", "11959682", "--out", "default").stdout)
        assert default["construct_evidence"]["AKT1"]["certificate"]["lot"] == "25446AU"
        assert "S473D" in Path(default["report"]).read_text(encoding="utf8")
        panels = ["pkis1-review", "pkis2", "s8", "emd1", "emd10", "rbc", "lincs", "kirhub"]
        run("--smiles", sample, "--panels", *panels, "--budget", "3", "--out", "multi")
        multi = json.loads((root / "multi/report.json").read_bytes())["panels"]
        assert [p["protocol"]["panel_id"] for p in multi] == [
            "pkis1-review",
            "pkis2-s4-review",
            "kcgs-v1-s8",
            *panels[3:],
        ]
        assert all(len(p["ranking"]) == 3 and p["probability"] == "HOLD" for p in multi)
        assert all(not p["construct_evidence"] for p in multi[1:])
        run("--smiles", sample, "--panels", "pkis1-review", "--budget", "192", "--out", "review")
        review = json.loads((root / "review/report.json").read_bytes())["panels"][0]
        assert review["construct_evidence"]["AKT1"] == default["construct_evidence"]["AKT1"]
        assert "G478S" in (root / "review/report.html").read_text(encoding="utf8")
        print(host, demo["selected"], "PASS")
