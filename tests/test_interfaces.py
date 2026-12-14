import asyncio
import json
import subprocess
import sys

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
            assert export["files"]["ranking.csv"] == expected["files"]["ranking.csv"]
            assert (tmp_path / "mcp" / export["report"]).exists()
            assert (await client.call_tool("export_report", {"run_id": "../out"})).isError
            with (case / "observations.csv").open("a") as stream:
                stream.write("demo,A3,1,4,toy,1\n")
            assert (await client.call_tool("run_analysis", {"input_id": scan["input_id"]})).isError

    asyncio.run(asyncio.wait_for(exercise(), timeout=45))
