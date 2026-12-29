"""Bundle the Zenodo matrices and the local engine without raw supplementary files."""

import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

here = Path(__file__).resolve().parent
archive = Path(sys.argv[1])
with archive.open("rb") as stream:
    if (
        hashlib.file_digest(stream, "sha256").hexdigest()
        != "b60a6e55114f4ff8b3413541c20dadf1df42e16ad7a2dd5087df4981b916838e"
    ):
        raise ValueError("Unexpected Zenodo archive")
prefix = "skills/kinasescout-portable/"
payload = {"run.py": (here / "run.py").read_bytes()}
for path in Path("src/kinasescout").rglob("*"):
    if path.suffix in (".py", ".csv", ".json"):
        payload["engine/" + path.relative_to("src").as_posix()] = path.read_bytes()
payload["engine/kinasescout-0.6.0.dist-info/METADATA"] = (
    b"Metadata-Version: 2.1\nName: kinasescout\nVersion: 0.6.0\n"
)
with ZipFile(archive) as z:
    for n in [
        "pkis1.csv",
        "compounds/pkis1_jaccard_distmat_ecfp4.csv",
        "compounds/pkis1_uniq_tested.can",
    ]:
        payload["reference/" + n] = z.read("data/raw/informers-1.0.2/data/" + n)
    for name in z.namelist():
        if name.startswith(
            ("runs/multipanel/phase04/", "runs/multipanel/pkis2/", "runs/multipanel/s8/")
        ) and name.endswith((".json", ".csv")):
            payload["panels/" + name.split("multipanel/")[1].removeprefix("phase04/")] = z.read(
                name
            )
    payload["evidence.json"] = z.read("runs/multipanel/evidence/evidence.json")
for host in ["ChatGPT", "Claude"]:
    meta = dict(
        name="kinasescout-portable",
        version="0.6.0",
        description="Compare kinase profiling panels and export assay rankings.",
    )
    manifest = ".claude-plugin/plugin.json"
    if host == "ChatGPT":
        manifest = "plugin.json"
        meta["$schema"] = "https://agent-plugins.org/schemas/1.0.0/plugin.schema.json"
        meta["extensions"] = {"com.openai": {"interface": {"displayName": "KinaseScout Portable"}}}
    with ZipFile(f"dist/KinaseScout-{host}-0.6.0.zip", "w", ZIP_DEFLATED) as out:
        out.writestr(manifest, json.dumps(meta))
        out.write("LICENSE", "LICENSE")
        out.write(here / "SKILL.md", prefix + "SKILL.md")
        out.write(here / "SOURCES.md", "DATA_SOURCES.md")
        for name, data in payload.items():
            out.writestr(prefix + "scripts/" + name, data)
