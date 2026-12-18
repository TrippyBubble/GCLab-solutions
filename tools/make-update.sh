#!/bin/bash
# Prepares the files of an app update for the public release repo (TrippyBubble/GCLab-solutions):
#   tools/make-update.sh VERSION [path/to/GCLab_VERSION_x64-setup.exe] [notes] [path/to/GCLab_VERSION_amd64.AppImage]
# (Linux: only the AppImage can update itself; a .deb is installed and updated by hand.)
# Takes dist/GCLab.app (build it first with tools/build-mac.sh, notarized for a release), packs it the way the
# updater expects (GCLab.app at the root of a .tar.gz), signs it and the Windows installer with the update key,
# and writes latest.json. Everything lands in dist/update-VERSION/. Nothing is uploaded: attach the files to the
# GitHub release vVERSION yourself (see docs/updates.md).
#
# The update key: TAURI_SIGNING_PRIVATE_KEY_PATH (default ~/.tauri/gclab-updater.key). Its password is asked once
# unless TAURI_SIGNING_PRIVATE_KEY_PASSWORD is set. The key never goes into this folder or any repo.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
here="$(cd "$(dirname "$0")/.." && pwd)"
cd "$here"

version="${1:?usage: tools/make-update.sh VERSION [windows-setup.exe] [notes]}"
exe="${2:-}"
notes="${3:-GCLab $version}"
appimage="${4:-}"
repo="https://github.com/TrippyBubble/GCLab-solutions/releases/download/v$version"
key="${TAURI_SIGNING_PRIVATE_KEY_PATH:-$HOME/.tauri/gclab-updater.key}"
[ -f "$key" ] || { echo "update key not found: $key" >&2; exit 1; }
export TAURI_SIGNING_PRIVATE_KEY_PATH="$key"
unset TAURI_SIGNING_PRIVATE_KEY

# the app must carry the public half of this key, or installed copies would reject the update
python3 - "$key.pub" <<'PY'
import json, sys
conf = json.load(open("src-tauri/tauri.conf.json"))["plugins"]["updater"]["pubkey"].strip()
pub = open(sys.argv[1]).read().strip()
if conf != pub:
    sys.exit("tauri.conf.json plugins.updater.pubkey is not the public key of " + sys.argv[1])
PY

app="dist/GCLab.app"
[ -d "$app" ] || { echo "no $app: run tools/build-mac.sh first" >&2; exit 1; }
have="$(/usr/libexec/PlistBuddy -c 'Print :CFBundleShortVersionString' "$app/Contents/Info.plist")"
[ "$have" = "$version" ] || { echo "$app is version $have, not $version (change \"version\" in tauri.conf.json and Cargo.toml, rebuild)" >&2; exit 1; }
xcrun stapler validate "$app" >/dev/null 2>&1 || echo "warning: $app is not notarized (fine for a test, not for a release)" >&2
[ -z "$appimage" ] || [ -f "$appimage" ] || { echo "no such file: $appimage" >&2; exit 1; }
if [ -n "$exe" ]; then
  [ -f "$exe" ] || { echo "no such file: $exe" >&2; exit 1; }
  case "$(basename "$exe")" in *"_${version}_"*) ;; *) echo "warning: $(basename "$exe") does not name version $version" >&2 ;; esac
fi

if [ -z "${TAURI_SIGNING_PRIVATE_KEY_PASSWORD+x}" ]; then
  read -r -s -p "Password of the update key (empty if none): " TAURI_SIGNING_PRIVATE_KEY_PASSWORD; echo
  export TAURI_SIGNING_PRIVATE_KEY_PASSWORD
fi

out="dist/update-$version"
rm -rf "$out" && mkdir -p "$out"
mac="GCLab_${version}_aarch64.app.tar.gz"
# no AppleDouble (._*) entries: the updater takes the first path part as the bundle name
COPYFILE_DISABLE=1 tar --no-mac-metadata -czf "$out/$mac" -C dist GCLab.app
npx tauri signer sign "$out/$mac" >/dev/null
if [ -n "$exe" ]; then
  win="$(basename "$exe")"
  cp "$exe" "$out/$win"
  npx tauri signer sign "$out/$win" >/dev/null
fi
if [ -n "$appimage" ]; then
  lin="$(basename "$appimage")"
  cp "$appimage" "$out/$lin"
  npx tauri signer sign "$out/$lin" >/dev/null
fi

python3 - "$out" "$version" "$notes" "$repo" "$mac" "${win:-}" "${lin:-}" <<'PY'
import json, sys, datetime
out, version, notes, repo, mac, win, lin = sys.argv[1:8]
sig = lambda f: open(f"{out}/{f}.sig").read().strip()
platforms = {"darwin-aarch64": {"url": f"{repo}/{mac}", "signature": sig(mac)}}
if win:
    platforms["windows-x86_64"] = {"url": f"{repo}/{win}", "signature": sig(win)}
if lin:
    platforms["linux-x86_64"] = {"url": f"{repo}/{lin}", "signature": sig(lin)}
feed = {
    "version": version,
    "notes": notes,
    "pub_date": datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
    "platforms": platforms,
}
json.dump(feed, open(f"{out}/latest.json", "w"), ensure_ascii=False, indent=2)
open(f"{out}/latest.json", "a").write("\n")
PY
rm -f "$out"/*.sig
echo "ready in $out:"
ls -l "$out"
echo "attach every file above to the release v$version of TrippyBubble/GCLab-solutions (with the dmg for new users)."
[ -n "$exe" ] || echo "no Windows installer given: Windows copies will not see v$version (latest.json lists only macOS)."
