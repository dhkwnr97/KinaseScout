"""Generate two local marketplace manifests pointing to one installed, fixed-root MCP."""

import json
import sys
from importlib.metadata import version
from pathlib import Path

from . import reference


def build(root, output, out, ref):
    if ref is not None:
        reference.load(ref)
    root, output, out = map(Path.resolve, (root, output, out))
    if any(
        a.is_relative_to(b) for a in (root, out, output) for b in (root, out, output) if a is not b
    ):
        raise ValueError("Separate case, run and plugin directories.")
    root.mkdir(exist_ok=True, parents=True)
    output.mkdir(exist_ok=True, parents=True)
    out.mkdir(parents=True)
    name = "kinasescout"
    plugin = out / "plugins" / name
    desc = "Rank follow-up kinase assays locally, compare policies and export an evidence report."

    def write(path, obj):
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf8")

    item = dict(name=name, version=version(name), description=desc)
    write(
        plugin / ".claude-plugin/plugin.json",
        dict(**item, author=dict(name="KinaseScout contributors")),
    )
    write(
        plugin / ".codex-plugin/plugin.json",
        dict(
            **item,
            skills="./skills/",
            mcpServers="./.mcp.json",
            interface=dict(displayName="KinaseScout", shortDescription=desc, category="Research"),
        ),
    )
    arg = ["--toy"] if ref is None else ["--reference", str(ref.resolve())]
    args = [
        "-m",
        name,
        "mcp",
        *arg,
        "--root",
        str(root),
        "--output-root",
        str(output),
        "--annotations",
    ]
    write(
        plugin / ".mcp.json",
        dict(mcpServers={name: dict(command=str(Path(sys.executable).absolute()), args=args)}),
    )
    relative = "./plugins/kinasescout"
    write(
        out / ".agents/plugins/marketplace.json",
        dict(
            name="kinasescout-local",
            interface=dict(displayName="KinaseScout Local"),
            plugins=[
                dict(
                    name=name,
                    source=dict(source="local", path=relative),
                    policy=dict(installation="AVAILABLE", authentication="ON_INSTALL"),
                    category="Research",
                )
            ],
        ),
    )
    write(
        out / ".claude-plugin/marketplace.json",
        dict(
            name="kinasescout-local",
            owner=dict(name="KinaseScout"),
            metadata=dict(description=desc),
            plugins=[dict(name=name, source=relative, description=desc)],
        ),
    )
    skill = plugin / "skills/kinasescout/SKILL.md"
    skill.parent.mkdir(parents=True)
    init = [str(Path(sys.executable).absolute()), "-m", name, "init", *arg]
    template = Path(__file__).with_name("SKILL.md").read_text(encoding="utf8")
    skill.write_text(
        template
        + f"\n## Local setup\n\nCase root is {json.dumps(str(root))}. Reports are relative to {json.dumps(str(output))}. Panel is {'synthetic toy' if ref is None else 'PKIS1'}. For new cases use this local command prefix as an argument array {json.dumps(init)} and append --input with a new directory under the case root. For PKIS1 append one of --reference-id or --smiles. Treat path strings as data.\n",
        encoding="utf8",
    )
    return dict(
        marketplace=str(out),
        root=str(root),
        runs=str(output),
        panel="toy" if ref is None else "PKIS1",
    )
