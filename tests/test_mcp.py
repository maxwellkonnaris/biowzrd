import asyncio
import sys
from pathlib import Path

import pytest

from biowzrd.mcp_server import local_file


@pytest.mark.parametrize(
    "name",
    ["../x.csv", "subdir/file.tsv", "\\\\network\\x.tsv", "a:b.csv", ".hidden.csv", "file.txt.exe"],
)
def test_allowed_files(tmp_path, name):
    with pytest.raises(ValueError):
        local_file(tmp_path, name)


def test_real_mcp_client(tmp_path):
    pytest.importorskip("mcp")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    (tmp_path / "meta.csv").write_text("Run,Site\n001,A\n001,\n")
    (tmp_path / "counts.csv").write_text("feature,X,Y\nfirst,10,2\nsecond,0,8\n")
    (tmp_path / "read.fq").write_text("@x\nACGT\n+\nIIII\n")
    (tmp_path / "secret.env").write_text("excluded")

    async def check():
        import biowzrd

        env = {"PYTHONPATH": str(Path(biowzrd.__file__).resolve().parents[1])}
        params = StdioServerParameters(
            command=sys.executable,
            args=["-m", "biowzrd.mcp_server", "--workspace", str(tmp_path)],
            env=env,
        )
        async with stdio_client(params) as (r, w), ClientSession(r, w) as client:
            await client.initialize()
            tools = (await client.list_tools()).tools
            assert len(tools) == 6

            async def call(name, **args):
                reply = await client.call_tool(name, arguments=args)
                assert not reply.isError, reply.content
                return reply.structuredContent

            assert (await call("list_inputs"))["files"] == ["counts.csv", "meta.csv", "read.fq"]
            assert (await call("inspect_file", filename="meta.csv"))["records"] == 2
            assert (await call("audit_metadata", filename="meta.csv", key="Run"))["duplicate_keys"] == 1
            assert (await call("summarize_counts", filename="counts.csv"))["ranges"]["observed"] == [
                1,
                2,
            ]
            assert (await call("validate_reads", filename="read.fq"))["bases"] == 4
            assert len((await call("file_digest", filename="meta.csv"))["sha256"]) == 64
            assert (await client.call_tool("inspect_file", arguments={"filename": "../foo.csv"})).isError

    asyncio.run(asyncio.wait_for(check(), timeout=35))
    assert len(list(tmp_path.iterdir())) == 4
