"""End to end: start `python -m genomemo.mcp_server` as a subprocess over stdio, connect with the
MCP SDK's own client, list the tools and call several. Synthetic lake only (GENOMEMO_DATA points at it),
Ensembl never called (GENOMEMO_OFFLINE=1).
"""

from __future__ import annotations

import json
import sys

import pytest
import synthetic_lake
from mcp import Client, StdioServerParameters
from mcp_types.version import MODERN_PROTOCOL_VERSIONS

from genomemo import tools


@pytest.fixture
def anyio_backend():
    return "asyncio"


@pytest.fixture
def data_dir(tmp_path):
    return synthetic_lake.build(tmp_path / "data")


def _params(data_dir) -> StdioServerParameters:
    return StdioServerParameters(
        command=sys.executable,
        args=["-m", "genomemo.mcp_server"],
        env={"GENOMEMO_DATA": str(data_dir), "GENOMEMO_DEFAULT_SAMPLE": "S1", "GENOMEMO_OFFLINE": "1"},
        cwd=str(data_dir),
    )


async def _call(client: Client, name: str, args: dict) -> tuple[dict, bool]:
    result = await client.call_tool(name, args)
    assert len(result.content) == 1 and result.content[0].type == "text"
    return json.loads(result.content[0].text), result.is_error


@pytest.mark.anyio
@pytest.mark.parametrize("mode", ["auto", "legacy"])  # 2026-07-28 discovery and the older initialize handshake
async def test_server_over_stdio(data_dir, mode):
    async with Client(_params(data_dir), mode=mode, read_timeout_seconds=60) as client:
        assert (client.protocol_version in MODERN_PROTOCOL_VERSIONS) is (mode == "auto")
        assert client.server_info.name == "genomemo"
        assert "Absence is not a result" in client.instructions
        assert "Default sample: S1" in client.instructions

        listing = await client.list_tools()
        by_name = {t.name: t for t in listing.tools}
        assert set(by_name) == set(tools.TOOLS)
        for name, spec in tools.TOOLS.items():
            assert by_name[name].input_schema == spec.input_schema
            assert by_name[name].description == spec.description
            assert by_name[name].annotations.read_only_hint is True
            assert by_name[name].annotations.open_world_hint is (name == "genotype_rsid")

        samples, err = await _call(client, "list_samples", {})
        assert not err and samples["default_sample"] == "S1" and samples["rsid_lookup_offline"] is True

        carried, err = await _call(client, "genotype_rsid", {"rsid": "rs1001"})
        assert not err
        assert [(a["status"], a["known_by"]) for a in carried["alleles"]] == [("het", "direct_call")]

        unknown, err = await _call(client, "genotype_rsid", {"rsid": "rs1003"})
        assert not err and unknown["alleles"][0]["status"] == "unknown"

        counted, err = await _call(client, "run_sql", {"query": "SELECT count(*) FROM calls WHERE sample = 'S1'"})
        assert not err and counted["rows"] == [[4]]

        refused, err = await _call(client, "run_sql", {"query": f"COPY (SELECT 1) TO '{data_dir}/lake/x.csv'"})
        assert err and "Only SELECT" in refused["error"]
        assert not (data_dir / "lake" / "x.csv").exists()

        bad, err = await _call(client, "genotype_site", {"chrom": "chr1", "pos": "one", "ref": "A", "alt": "G"})
        assert err and "pos: expected integer" in bad["error"]

        missing, err = await _call(client, "no_such_tool", {})
        assert err and "list_samples" in missing["tools"]
