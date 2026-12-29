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
        with ZipFile(f"dist/KinaseScout-{host}-0.6.0.zip") as z:
            manifest = "plugin.json" if host == "ChatGPT" else ".claude-plugin/plugin.json"
            assert json.loads(z.read(manifest))["version"] == "0.6.0"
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
        print(host, demo["selected"], "PASS")
