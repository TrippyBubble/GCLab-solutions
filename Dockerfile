# GCLab without a window: the Rust core and the MCP server (gclab-mcp) in a small Linux image.
# How to run it: docs/docker.md.

FROM rust:1-slim-bookworm AS build
WORKDIR /src
COPY . .
RUN cargo build --release --locked -p gclab-mcp \
 && cp target/release/gclab-mcp /usr/local/bin/gclab-mcp

FROM debian:bookworm-slim
ARG VERSION=dev
LABEL org.opencontainers.image.title="GCLab" \
      org.opencontainers.image.description="GCLab core as an MCP server for AI assistants and pipelines" \
      org.opencontainers.image.source="https://github.com/TrippyBubble/GCLab-solutions" \
      org.opencontainers.image.url="https://github.com/TrippyBubble/GCLab-solutions" \
      org.opencontainers.image.licenses="GPL-3.0-or-later" \
      org.opencontainers.image.version="${VERSION}"
# The server needs no network and no system libraries beyond libc: a user and the data folder are all it adds.
RUN useradd --create-home --uid 1000 gclab \
 && mkdir /data && chown gclab:gclab /data
COPY --from=build /usr/local/bin/gclab-mcp /usr/local/bin/gclab-mcp
COPY LICENSE ADDITIONAL-TERMS.md /usr/share/doc/gclab/
USER gclab
ENV GCLAB_FOLDER=/data
WORKDIR /data
VOLUME /data
ENTRYPOINT ["gclab-mcp"]
