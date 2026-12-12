# Connect a local assistant

KinaseScout runs over standard input and output (stdio). It reads four named files per case and writes a new report for each run. The server makes no network requests. Your host may transmit tool responses to its model provider. Use de-identified case and source labels, and keep private data outside shared folders.

## Install and check the executable

Install the release wheel with both optional extras in a dedicated environment. These Windows PowerShell commands use the active Python 3.11+ installation.

```powershell
python -m venv .ks
.\.ks\Scripts\python.exe -m pip install "kinasescout[chem,mcp] @ https://github.com/dhkwnr97/KinaseScout/releases/download/v0.1.0/kinasescout-0.1.0-py3-none-any.whl"
.\.ks\Scripts\kinasescout.exe init --toy --input cases/demo
(Resolve-Path .\.ks\Scripts\kinasescout.exe).Path
```

On Linux or macOS use `.ks/bin/python` and `.ks/bin/kinasescout`. Keep the input root narrow and separate from the output root. Use a trusted directory that other accounts cannot modify.

## Configure a host

Replace the example absolute paths with your paths. The first example assumes you ran the commands above in `C:/Research`. Merge the following section into your [Codex configuration](https://developers.openai.com/codex/mcp/).

```toml
[mcp_servers.kinasescout]
command = "C:/Research/.ks/Scripts/kinasescout.exe"
args = ["mcp", "--toy", "--root", "C:/Research/cases", "--output-root", "C:/Research/runs"]
```

For [Claude Code](https://code.claude.com/docs/en/mcp), register a local server from the intended project directory.

```powershell
claude mcp add --transport stdio kinasescout -- C:/Research/.ks/Scripts/kinasescout.exe mcp --toy --root C:/Research/cases --output-root C:/Research/runs
```

For hosts that accept a JSON `mcpServers` configuration, use the same executable and arguments.

```json
{
  "mcpServers": {
    "kinasescout": {
      "command": "C:/Research/.ks/Scripts/kinasescout.exe",
      "args": ["mcp", "--toy", "--root", "C:/Research/cases", "--output-root", "C:/Research/runs"]
    }
  }
}
```

Restart the host after configuration. This project tests the SDK client and server together. Host-specific installation and marketplace distribution are outside that test.

> Use KinaseScout on the demo folder. Compare the five selected assays with the structural neighbors, explain the exclusions and give me the report path.

The synthetic blend should return A3, A7, A4, A5 and A6. It excludes measured A1 and A2, primary target A9 and disabled A10. For real cases, prepare the [reference files](../README.md#use-the-pkis1-reference), replace `"--toy"` in the argument list with `"--reference", "C:/Research/reference"` and restart the host. Use cases initialized with that reference.

## Tool contract

| Call | Result |
| --- | --- |
| `inspect_input(relative_dir)` | Input ID, eligibility, counts, conditions and warnings |
| `run_analysis(input_id)` | New run ID, primary selection, evidence IDs and warnings |
| `compare_methods(run_id)` | Selected assays for every policy |
| `get_evidence(run_id, evidence_id)` | One disclosed observation summary, its source and units |
| `export_report(run_id)` | Paths relative to the output root and file hashes |

IDs are scoped to a server session. Files persist on disk. If an input changes, inspect it again. Use the CLI to diagnose an invalid case. No tool accepts a truth file. A [companion skill](../skills/kinasescout/SKILL.md) describes how to report results and uncertainty. Installing the skill alone does not start the server.
