#!/bin/bash
# Makes the update signing key once and puts its public half into src-tauri/tauri.conf.json.
#   tools/updater-key.sh
# The private key stays in ~/.tauri/gclab-updater.key (outside this folder). Keep a copy of it offline: without
# it installed copies can never be updated again. Running this again with a key already there only re-copies
# the public key.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
cd "$(dirname "$0")/.."
key="${TAURI_SIGNING_PRIVATE_KEY_PATH:-$HOME/.tauri/gclab-updater.key}"
if [ ! -f "$key" ]; then
  mkdir -p "$(dirname "$key")"
  npx tauri signer generate -w "$key"
fi
chmod 600 "$key"
cp "$key.pub" src-tauri/updater.pub
python3 - <<'PY'
import json
p = "src-tauri/tauri.conf.json"
c = json.load(open(p))
c["plugins"]["updater"]["pubkey"] = open("src-tauri/updater.pub").read().strip()
json.dump(c, open(p, "w"), ensure_ascii=False, indent=2)
open(p, "a").write("\n")
PY
echo "public key is in src-tauri/tauri.conf.json; private key: $key (keep a copy offline)"
