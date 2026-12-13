"""Exercise one generated local MCP manifest against the public reference example."""

import asyncio
import json
import sys
from pathlib import Path

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client


async def check(config):
    server = json.loads(config.read_bytes())["mcpServers"]["kinasescout"]
    async with (
        stdio_client(StdioServerParameters(**server)) as streams,
        ClientSession(*streams) as c,
    ):
        await c.initialize()

        async def call(tool, **args):
            r = await c.call_tool(tool, args)
            assert not r.isError, r.content
            return r.structuredContent

        scan = await call("inspect_input", relative_dir="pkis-demo")
        run = await call("run_analysis", input_id=scan["input_id"])
        rid = run["run_id"]
        assert "PLK1" in run["selected"]
        assert (await call("compare_methods", run_id=rid))["selected"]["square_blend"] == run[
            "selected"
        ]
        report = await call("export_report", run_id=rid)
        assert (
            await c.call_tool("explain_sites", dict(run_id=rid, dataset_id="../sororin"))
        ).isError
        exp = await call("explain_sites", run_id=rid, dataset_id="sororin")
        assert exp["matched"] == 1 and report == await call("export_report", run_id=rid)
        print(json.dumps(dict(report=report, explanation=exp, selected=run["selected"])))


if __name__ == "__main__":
    asyncio.run(check(Path(sys.argv[1])))
