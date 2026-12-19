# GCLab for an AI assistant (MCP)

GCLab can act as a tool for an AI assistant. The assistant asks GCLab the questions it cannot answer by
itself — where an enzyme cuts, what a primer pair would amplify, which elements a plasmid carries — and GCLab
answers with the same numbers its own window shows, because it is the same core doing the work.

The connection follows the [Model Context Protocol](https://modelcontextprotocol.io) (MCP). Any assistant that
can start a local MCP server can use GCLab: Claude Desktop, Claude Code, Codex, Cursor, VS Code with an MCP
extension, and others. ChatGPT itself is not one of them: it connects only to MCP servers that live on the
internet, while GCLab runs on your own machine.

## How it works

GCLab started with `--mcp` opens no window. It reads JSON-RPC requests on standard input and writes the answers
on standard output, which is what an MCP client expects of a local server. You never start it yourself: you give
the assistant the command, and the assistant starts and stops its own copy as it needs it.

There is no network service and no account. Nothing listens on a port, and nothing leaves the machine except
through the assistant itself.

## Connecting

The settings are in the app: **Settings → AI assistant**. The page shows the block to copy, with the real path
to the installed GCLab and to your project folder, and a button that copies it. That path is the one to
trust: the table below is only for when the app will not open. If you would rather write it by
hand, it looks like this:

```json
{
  "mcpServers": {
    "gclab": {
      "command": "/Applications/GCLab.app/Contents/MacOS/GCLab",
      "args": ["--mcp"],
      "env": { "GCLAB_FOLDER": "/Users/you/Documents/GCLab" }
    }
  }
}
```

The command is the GCLab program itself:

| System | Path |
|---|---|
| macOS | `/Applications/GCLab.app/Contents/MacOS/GCLab` |
| Windows | `%LOCALAPPDATA%\GCLab\GCLab.exe` (the installer installs for the current user) |
| Linux (deb) | `/usr/bin/gclab` |
| Linux (AppImage) | the path of the `.AppImage` file |

`GCLAB_FOLDER` is the folder of sequence files the assistant may read. Left out, GCLab uses its usual project
folder (`Documents/GCLab`). Point it somewhere else to give the assistant a smaller set of files.

Where the block goes depends on the app: `claude_desktop_config.json` for Claude Desktop, `.mcp.json` for Claude
Code, the MCP settings panel in Cursor or VS Code. Codex keeps the same three fields in `~/.codex/config.toml`,
in TOML rather than JSON:

```toml
[mcp_servers.gclab]
command = "/Applications/GCLab.app/Contents/MacOS/GCLab"
args = ["--mcp"]
env = { GCLAB_FOLDER = "/Users/you/Documents/GCLab" }
```

**Restart the AI app afterwards** — assistants read their MCP
settings only when they start.

To check the server without an assistant, ask it for its tools from a terminal:

```sh
echo '{"jsonrpc":"2.0","id":1,"method":"tools/list"}' | /Applications/GCLab.app/Contents/MacOS/GCLab --mcp
```

A line of JSON listing the tools comes back. Nothing comes back if the path is wrong.

## What the assistant can do

Sixteen tools. Positions are 1-based and inclusive, as in the GCLab window, and a region of a circular molecule
may run across the origin.

| Tool | What it answers |
|---|---|
| `list_sequences` | the files in the project folder, with length and topology |
| `read_sequence` | a molecule: length, topology, GC and its annotated features |
| `get_region` | the bases of a region, either strand |
| `restriction_sites` | where enzymes cut: positions, site, ends; by default the enzymes that cut once or twice |
| `digest` | the fragments of a digest with their lengths and ends |
| `design_primers` | a primer pair for a region: sequences, Tm, GC, product, warnings |
| `analyze_primer` | one primer: length, GC, Tm, hairpin, self-dimers, where it binds |
| `pcr` | the products of a primer pair on a molecule, with the primer-dimer |
| `crispr_guides` | guides: spacer, PAM, cut position, GC, score, off-targets |
| `annotate` | known elements found by GCLab's element library, annotated file or not |
| `find_orfs` | open reading frames: position, strand, frame, length |
| `find_motif` | a motif in bases (IUPAC, mismatches allowed) or amino acids |
| `protein` | a CDS translated, with mass, pI, charge, extinction coefficient and GRAVY |
| `enzyme_info` | a restriction enzyme in REBASE: site, cut, ends, suppliers, isoschizomers |
| `dna_tools` | reverse complement, GC, melting temperature or mass of a pasted sequence |
| `save_sequence` | writes a **new** GenBank file into the project folder |

A file is named the way you would name it out loud: `pUC19`, `puc19.gb` or a full path all find the same file,
and a wrong name is answered with the list of what the folder holds.

## Limits of this solution

GCLab is a desktop program with an MCP mode, not a hosted service, and that shows:

- **Your sequences go to the assistant.** Everything the assistant reads through GCLab it sends to its own
  provider. With an online assistant, do not connect a folder holding sequences you may not share.
- **Restart the AI app** after changing these settings, and again after installing a new version of GCLab: the
  path inside the settings stays the same, but the app keeps the old server process until it restarts.
- **The assistant works beside the window, not inside it.** It starts its own copy of GCLab, so what it does is
  not shown in the open window, and the window's unsaved changes are not visible to it. Save a file before
  asking about it, and reopen a file the assistant has written.
- **It never edits your files.** The tools read everything in the project folder and can write new files;
  changing or deleting what is there is left to you. `save_sequence` adds a number to a name already in use
  rather than overwrite it.
- **Only the project folder**, unless the assistant is given a full path to a file elsewhere.
- **One request at a time.** The server answers requests in order; a long annotation holds the next question.
- **No resources, no prompts, no progress.** Only tools are offered. A tool either answers or returns an error.
- **An assistant can misread an answer** or call the wrong tool. Check what matters — a primer you are about to
  order, an enzyme you are about to buy — in the GCLab window itself.

## For developers

The server is the `gclab-mcp` crate (`crates/mcp`). Besides the library the app calls, the crate builds a `gclab-mcp` binary that runs the server alone, with no window and no desktop libraries; it is what the Docker image ships (see [docker.md](docker.md)). It speaks protocol versions `2025-06-18`, `2025-03-26` and
`2024-11-05`, echoing the one the client asks for when it knows it. Every tool is one entry in
`crates/mcp/src/tools.rs`: a name, a description, its arguments, and a `call` arm that goes through
`gclab_engine::call`, the same door the window uses. A tool that fails answers with `isError: true` and a
sentence saying what was wrong, which is what the protocol asks for, so the assistant can correct itself; only
an unknown tool or broken JSON is a JSON-RPC error.
