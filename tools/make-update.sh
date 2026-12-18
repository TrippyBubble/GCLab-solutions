#!/bin/bash
# Prepares the files of an app update for the public release repo (TrippyBubble/GCLab-solutions):
#   tools/make-update.sh VERSION "notes" [installer or package ...]
# Takes dist/GCLab.app (build it first with tools/build-mac.sh, notarized for a release), packs it the way the
# updater expects (GCLab.app at the root of a .tar.gz) and signs it with the update key. Every other file given is
# copied beside it; Windows installers (*-setup.exe) and Linux AppImages are signed too and listed in latest.json,
# for x86-64 or, when the file name says arm64/aarch64, for ARM64. A .deb is copied only (it is updated by hand).
# Everything lands in dist/update-VERSION/. Nothing is uploaded (see docs/updates.md).
#
# The update key: TAURI_SIGNING_PRIVATE_KEY_PATH (default ~/.tauri/gclab-updater.key). Its password is asked once
# unless TAURI_SIGNING_PRIVATE_KEY_PASSWORD is set. The key never goes into this folder or any repo.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
here="$(cd "$(dirname "$0")/.." && pwd)"
cd "$here"

version="${1:?usage: tools/make-update.sh VERSION \"notes\" [files...]}"
notes="${2:-GCLab $version}"
shift $(( $# >= 2 ? 2 : $# ))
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
for f in ${@+"$@"}; do
  [ -f "$f" ] || { echo "no such file: $f" >&2; exit 1; }
  case "$(basename "$f")" in *"_${version}_"*) ;; *) echo "warning: $(basename "$f") does not name version $version" >&2 ;; esac
done

if [ -z "${TAURI_SIGNING_PRIVATE_KEY_PASSWORD+x}" ]; then
  read -r -s -p "Password of the update key (empty if none): " TAURI_SIGNING_PRIVATE_KEY_PASSWORD; echo
  export TAURI_SIGNING_PRIVATE_KEY_PASSWORD
fi

out="dist/update-$version"
rm -rf "$out" && mkdir -p "$out"
# one archive per app: a universal app serves both Mac platforms
archs="$(lipo -archs "$app/Contents/MacOS/gclab" 2>/dev/null || echo arm64)"
case "$archs" in
  *x86_64*arm64*|*arm64*x86_64*) mac="GCLab_${version}_universal.app.tar.gz"; entries="darwin-aarch64=$mac darwin-x86_64=$mac" ;;
  *x86_64*) mac="GCLab_${version}_x64.app.tar.gz"; entries="darwin-x86_64=$mac" ;;
  *) mac="GCLab_${version}_aarch64.app.tar.gz"; entries="darwin-aarch64=$mac" ;;
esac
# no AppleDouble (._*) entries: the updater takes the first path part as the bundle name
COPYFILE_DISABLE=1 tar --no-mac-metadata -czf "$out/$mac" -C dist GCLab.app
npx tauri signer sign "$out/$mac" >/dev/null

for f in ${@+"$@"}; do
  name="$(basename "$f")"
  cp "$f" "$out/$name"
  case "$name" in *arm64*|*aarch64*) arch=aarch64 ;; *) arch=x86_64 ;; esac
  case "$name" in
    *-setup.exe) os=windows ;;
    *.AppImage) os=linux ;;
    *) continue ;;
  esac
  npx tauri signer sign "$out/$name" >/dev/null
  entries="$entries $os-$arch=$name"
done

python3 - "$out" "$version" "$notes" "$repo" $entries <<'PY'
import json, sys, datetime
out, version, notes, repo = sys.argv[1:5]
platforms = {}
for e in sys.argv[5:]:
    key, name = e.split("=", 1)
    platforms[key] = {"url": f"{repo}/{name}", "signature": open(f"{out}/{name}.sig").read().strip()}
feed = {
    "version": version,
    "notes": notes,
    "pub_date": datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z"),
    "platforms": platforms,
}
json.dump(feed, open(f"{out}/latest.json", "w"), ensure_ascii=False, indent=2)
open(f"{out}/latest.json", "a").write("\n")
print("latest.json platforms:", ", ".join(sorted(platforms)))
PY
rm -f "$out"/*.sig
echo "ready in $out:"
ls -l "$out"
