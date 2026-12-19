# GCLab in Docker

The Docker image is GCLab without its window: the Rust core and the MCP server (`gclab-mcp`, the same server
that `GCLab --mcp` runs) in a small Linux image. It is for machines where the desktop app does not fit —
servers, pipelines, a shared lab machine, an AI assistant that should only see one folder.

```sh
docker pull ghcr.io/trippybubble/gclab:latest
```

The image is built for `linux/amd64` and `linux/arm64` (Apple silicon, Raspberry Pi 4/5, ARM servers), so the
same tag works on both. Tags: the version (`1.0.2`), `latest` for the newest release, `edge` for a build from
`main` made by hand between releases.

## Folders

The server reads and writes sequence files in `/data` inside the container. Mount the folder you want it to see
there; nothing else on the machine is visible to it.

```sh
docker run --rm -i -v "$PWD:/data" ghcr.io/trippybubble/gclab
```

The server runs as user 1000. On Linux, if your files belong to another user, pass your own ids so that new
files it writes are yours: `--user "$(id -u):$(id -g)"`. On macOS and Windows Docker Desktop handles this
itself.

The server needs no network: add `--network none` to be sure that nothing leaves the container.

## Connecting an AI assistant

Give the assistant `docker` as the command and the rest as arguments. The `-i` is required (the assistant
talks to the server over standard input); `--rm` removes the container when the assistant closes it.

```json
{
  "mcpServers": {
    "gclab": {
      "command": "docker",
      "args": ["run", "--rm", "-i", "--network", "none",
               "-v", "/Users/you/Documents/GCLab:/data",
               "ghcr.io/trippybubble/gclab:latest"]
    }
  }
}
```

Use the full path of the folder: assistants do not expand `~` or `$PWD`. Restart the AI app afterwards. Pull
the image once before connecting, so the first start does not wait for the download. The tools and the limits
are the same as for the desktop app, see [mcp.md](mcp.md); the difference is that the assistant sees only the
mounted folder, even when it names a full path.

## Using it from a script

Every request is one line of JSON-RPC on standard input, every answer one line on standard output, so a
pipeline can call the tools without an assistant:

```sh
printf '%s\n' \
  '{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"name":"restriction_sites","arguments":{"file":"pUC19.gb","enzymes":["EcoRI","HindIII"]}}}' \
  '{"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"digest","arguments":{"file":"pUC19.gb","enzymes":["EcoRI","PvuII"]}}}' \
| docker run --rm -i --network none -v "$PWD:/data" ghcr.io/trippybubble/gclab
```

Each answer carries the tool's result as JSON text in `result.content[0].text`. `tools/list` describes every
tool and its arguments.

## Building it yourself

```sh
docker build -t gclab .
```

The build compiles the `gclab-mcp` crate in the Rust image and copies the one binary into a Debian slim base
(about 130 MB unpacked). The workflow `.github/workflows/docker.yml` builds both architectures on native
runners, checks that each image answers `tools/list`, and publishes them under one tag when a release is
published; it can also be started by hand from the Actions tab, which publishes `edge`.
