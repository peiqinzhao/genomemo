"""MCP server over stdio for the genomemo tools.

    uv run python -m genomemo.mcp_server

Names, descriptions, input schemas and the rules sent as server instructions all come from
`genomemo.tools`; this module only adapts them to MCP (official Python SDK, low-level
`Server`, since the schemas are written by hand). Tool input is validated by `tools.run_tool`;
a tool failure comes back as a result with isError=true so the model can read and correct it.

Each call runs in a worker thread, one at a time: every DuckDB connection may take a large
share of RAM, and a client may fire tool calls in parallel. No OpenTelemetry middleware: nothing
about the calls is recorded outside this process. stdout carries the protocol, so nothing else
may print to it (DuckDB's progress bar is off in `db._configure`).

Environment: GENOMEMO_DEFAULT_SAMPLE, GENOMEMO_OFFLINE (see `tools`), GENOMEMO_DATA (see `config`). bcftools must be
on PATH for genotype_site and for rsIDs resolved through Ensembl.
"""

from __future__ import annotations

import anyio
from mcp.server import Server, ServerRequestContext
from mcp.server.stdio import stdio_server
from mcp.types import (
    CallToolRequestParams,
    CallToolResult,
    ListToolsResult,
    PaginatedRequestParams,
    TextContent,
    Tool,
    ToolAnnotations,
)

from . import __version__, tools


def _mcp_tool(spec: tools.ToolSpec) -> Tool:
    return Tool(
        name=spec.name,
        description=spec.description,
        input_schema=spec.input_schema,
        annotations=ToolAnnotations(
            read_only_hint=True, destructive_hint=False, idempotent_hint=True, open_world_hint=spec.open_world
        ),
    )


def build_server() -> Server:
    listing = ListToolsResult(tools=[_mcp_tool(s) for s in tools.TOOLS.values()])
    one_at_a_time = anyio.CapacityLimiter(1)

    async def list_tools(ctx: ServerRequestContext, params: PaginatedRequestParams | None) -> ListToolsResult:
        return listing

    async def call_tool(ctx: ServerRequestContext, params: CallToolRequestParams) -> CallToolResult:
        payload, is_error = await anyio.to_thread.run_sync(
            tools.run_tool, params.name, params.arguments, limiter=one_at_a_time
        )
        return CallToolResult(content=[TextContent(type="text", text=tools.to_json(payload))], is_error=is_error)

    server = Server(
        "genomemo",
        version=__version__,
        title="genomemo",
        description="Read-only, local access to one person's whole-genome data.",
        instructions=tools.instructions(),
        on_list_tools=list_tools,
        on_call_tool=call_tool,
    )
    server.middleware = []  # drop the default OpenTelemetry span middleware
    return server


async def serve() -> None:
    server = build_server()
    async with stdio_server() as (read_stream, write_stream):
        await server.run(read_stream, write_stream, server.create_initialization_options())


def main() -> None:
    anyio.run(serve)


if __name__ == "__main__":
    main()
