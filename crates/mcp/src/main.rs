//! `gclab-mcp`: the MCP server on its own, without the desktop app around it. It is the same server that
//! `GCLab --mcp` runs, for machines with no window system: servers, pipelines and the Docker image
//! (see docs/docker.md). The project folder comes from `GCLAB_FOLDER`.

fn main() {
    gclab_mcp::serve();
}
