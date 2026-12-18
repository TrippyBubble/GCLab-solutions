#!/bin/bash
# Builds GCLab for Linux (x86-64): an AppImage and a .deb package.
#   tools/build-linux.sh        → target/release/bundle/appimage/GCLab_VERSION_amd64.AppImage
#                                  target/release/bundle/deb/GCLab_VERSION_amd64.deb
# Needs: Node 22+, Rust, and the WebKitGTK development packages. On Ubuntu 24.04 or Debian 13:
#   sudo apt install libwebkit2gtk-4.1-dev libgtk-3-dev librsvg2-dev libayatana-appindicator3-dev patchelf
# The Linux settings (bundle targets, a plain window frame) are in src-tauri/tauri.linux.conf.json, which Tauri
# merges into tauri.conf.json on Linux by itself.
# The updater only updates the AppImage. Its update signature is made with tools/make-update.sh on the machine that
# holds the update key; the key never goes into this repository.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
here="$(cd "$(dirname "$0")/.." && pwd)"
cd "$here"
[ -d node_modules ] || npm ci --no-audit --no-fund
npx tauri build --bundles appimage,deb
ls -l target/release/bundle/appimage/*.AppImage target/release/bundle/deb/*.deb
