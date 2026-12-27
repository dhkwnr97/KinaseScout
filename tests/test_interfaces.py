import asyncio
import json
import subprocess
import sys
from pathlib import Path

import pytest


def cli(*args, code=0):
    res = subprocess.run(
        [sys.executable, "-m", "kinasescout", *map(str, args)], text=True, capture_output=True
    )
    assert res.returncode == code, res.stderr
    if code:
        assert "Traceback" not in res.stderr
        return res.stderr
    return json.loads(res.stdout)


def test_cli_toy_roundtrip_and_no_overwrite(tmp_path):
    case = tmp_path / "case"
    out = tmp_path / "runs"
    cli("init", "--toy", "--input", case)
    cli("init", "--toy", "--input", case, code=2)
    summary = cli("inspect", "--toy", "--input", case)
    result = cli("run", "--toy", "--input", case, "--out", out)
    assert result["input_id"] == summary["input_id"]
    truth = tmp_path / "truth.csv"
    truth.write_text("compound_id,assay_id,inhibition_pct,source_id\ndemo,A3,90,eval\n")
    assert cli("evaluate", "--run", out / result["run_id"], "--truth", truth)["policies"]["blend"][
        "hit"
    ]
    cli("run", "--toy", "--input", case, "--truth", truth, code=2)


def test_local_stdio_connector_roundtrip(tmp_path):
    mcp = pytest.importorskip("mcp")
    from mcp.client.stdio import stdio_client

    case = tmp_path / "cases" / "case"
    cli("init", "--toy", "--input", case)
    expected = cli("run", "--toy", "--input", case, "--out", tmp_path / "cli")

    async def exercise():
        params = mcp.StdioServerParameters(
            command=sys.executable,
            args=[
                "-m",
                "kinasescout",
                "mcp",
                "--toy",
                "--root",
                str(case.parent),
                "--output-root",
                str(tmp_path / "mcp"),
            ],
        )
        async with stdio_client(params) as streams, mcp.ClientSession(*streams) as client:
            await client.initialize()
            names = {tool.name for tool in (await client.list_tools()).tools}
            assert names == {
                "inspect_input",
                "run_analysis",
                "compare_methods",
                "get_evidence",
                "export_report",
            }
            for path in ("../case", str(case), "C:case", "..\\case"):
                assert (await client.call_tool("inspect_input", {"relative_dir": path})).isError

            async def call(tool, **args):
                response = await client.call_tool(tool, args)
                assert not response.isError, response.content
                return response.structuredContent

            scan = await call("inspect_input", relative_dir="case")
            job = await call("run_analysis", input_id=scan["input_id"])
            assert job["assay_plan"]["ordered_assays"] == job["selected"]
            assert job["assay_plan"]["batch_probability"] is None
            assert job["selected"] == expected["selected"]["blend"]
            assert job["observed_performance"] is None
            rid = job["run_id"]
            assert (await call("compare_methods", run_id=rid))["selected"] == expected["selected"]
            assert (await call("get_evidence", run_id=rid, evidence_id="E001"))[
                "inhibition_pct"
            ] == 95
            export = await call("export_report", run_id=rid)
            report = tmp_path / "mcp" / export["report"]
            saved = json.loads(report.with_name("run.json").read_bytes())
            html = report.read_text(encoding="utf8")
            for key in ("input_id", "effective_policy", "release_decision", "assay_plan"):
                assert expected[key] == job[key] == saved[key]
            assert job["input_id"] in html and job["release_decision"]["reason"] in html
            assert f"Effective {job['effective_policy']}" in html
            assert ", ".join(job["selected"]) in html
            assert "A1 · 95% · toy" in html
            assert scan["release_decision"] == job["release_decision"] == export["release_decision"]
            assert (
                job["assay_plan"]["construct_evidence"]
                == export["assay_plan"]["construct_evidence"]
            )
            assert export["files"]["ranking.csv"] == expected["files"]["ranking.csv"]
            assert (tmp_path / "mcp" / export["report"]).exists()
            assert (await client.call_tool("export_report", {"run_id": "../out"})).isError
            with (case / "observations.csv").open("a") as stream:
                stream.write("demo,A3,1,4,toy,1\n")
            assert (await client.call_tool("run_analysis", {"input_id": scan["input_id"]})).isError

    asyncio.run(asyncio.wait_for(exercise(), timeout=45))


def test_profile_policy_is_bound_to_mcp_inspection(tmp_path):
    mcp = pytest.importorskip("mcp")
    pytest.importorskip("scipy")
    from mcp.client.stdio import stdio_client

    root = Path("data/raw/informers-1.0.2/data").resolve()
    if not (root / "pkis1.csv").exists():
        pytest.skip("Local PKIS1 files are optional.")
    case = tmp_path / "cases" / "case"
    cli("init", "--reference", root, "--input", case, "--reference-id", "11959682")
    with (case / "observations.csv").open("a", encoding="utf-8") as stream:
        stream.write("query,AKT2,1,91.13,replay,1\n")

    async def exercise():
        params = mcp.StdioServerParameters(
            command=sys.executable,
            args=[
                "-m",
                "kinasescout",
                "mcp",
                "--reference",
                str(root),
                "--root",
                str(case.parent),
                "--output-root",
                str(tmp_path / "out"),
            ],
        )
        async with stdio_client(params) as streams, mcp.ClientSession(*streams) as client:
            await client.initialize()
            tokens = {}
            for policy in ("anchor_stack", "twin", "square_blend"):
                scan = await client.call_tool(
                    "inspect_input", {"relative_dir": "case", "policy": policy}
                )
                assert not scan.isError, scan.content
                tokens[policy] = scan.structuredContent["input_id"]
            assert len(set(tokens.values())) == 3
            for policy, token in tokens.items():
                job = await client.call_tool("run_analysis", {"input_id": token})
                assert not job.isError, job.content
                result = job.structuredContent
                assert result["effective_policy"] == policy
                assert result["assay_plan"]["batch_probability"] is None
                assert set(result["assay_plan"]["breakdown"]) == set(result["selected"])
                assert "AKT2" not in result["selected"]

    asyncio.run(asyncio.wait_for(exercise(), timeout=60))
