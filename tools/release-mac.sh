#!/bin/bash
# The macOS side of a release, gentle on the machine (4 build jobs, low priority):
#   tools/release-mac.sh BUILD "notes" [Windows installer, Linux AppImage or .deb ...]
# 1. builds dist/GCLab.app with tools/build-mac.sh BUILD, notarized (needs APPLE_API_KEY, APPLE_API_ISSUER,
#    APPLE_API_KEY_PATH or a notarytool profile); universal (Apple silicon + Intel) unless MAC_TARGET says otherwise,
# 2. packs dist/GCLab-VERSION.dmg in the EnzyMed layout (tools/dmg), signs, notarizes and staples it,
# 3. runs tools/make-update.sh for the update files (asks the update key's password),
# 4. adds copies under fixed names for the README's download buttons and SHA256SUMS.txt.
# Uploads nothing.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
here="$(cd "$(dirname "$0")/.." && pwd)"
cd "$here"
build="${1:?usage: tools/release-mac.sh BUILD \"notes\" [files...]}"
version="$(python3 -c 'import json;print(json.load(open("src-tauri/tauri.conf.json"))["version"])')"
notes="${2:-GCLab $version}"
shift $(( $# >= 2 ? 2 : $# ))
for f in ${@+"$@"}; do [ -f "$f" ] || { echo "no such file: $f" >&2; exit 1; }; done
grep -q '"pubkey": "REPLACE_WITH' src-tauri/tauri.conf.json && { echo "no update key yet: run tools/updater-key.sh first" >&2; exit 1; }
[ -f "${TAURI_SIGNING_PRIVATE_KEY_PATH:-$HOME/.tauri/gclab-updater.key}" ] || { echo "update key missing: run tools/updater-key.sh first" >&2; exit 1; }

export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-4}"
NOTARIZE=1 nice -n 10 tools/build-mac.sh "$build" 2>&1 | tee "build-$version-$build.log"

ident="$(security find-identity -v -p codesigning | sed -n 's/.*"\(Developer ID Application:[^"]*\)".*/\1/p' | head -1)"
[ -n "$ident" ] || { echo "no Developer ID Application identity in the keychain" >&2; exit 1; }
dmg="dist/GCLab-$version.dmg"
rm -f "$dmg"
# dmgbuild lays out the window without driving Finder; it lives in its own venv, installed once
venv=.build/dmgbuild-venv
[ -x "$venv/bin/dmgbuild" ] || { python3 -m venv "$venv" && "$venv/bin/pip" -q install dmgbuild; }
alias_dir="$(mktemp -d)"
swift tools/dmg/make-applications-alias.swift "$alias_dir/Applications" 0.798
"$venv/bin/dmgbuild" -s tools/dmg/settings.py -D app=dist/GCLab.app -D background=tools/dmg/background.png \
  -D applications="$alias_dir/Applications" "GCLab $version" "$dmg" >/dev/null
rm -rf "$alias_dir"
hdiutil verify "$dmg" >/dev/null
codesign --sign "$ident" --timestamp "$dmg"
if [ -n "${APPLE_API_KEY:-}" ] && [ -n "${APPLE_API_ISSUER:-}" ] && [ -n "${APPLE_API_KEY_PATH:-}" ]; then
  xcrun notarytool submit "$dmg" --key "$APPLE_API_KEY_PATH" --key-id "$APPLE_API_KEY" --issuer "$APPLE_API_ISSUER" --wait
else
  xcrun notarytool submit "$dmg" --keychain-profile "${NOTARY_PROFILE:-gclab}" --wait
fi
xcrun stapler staple "$dmg"
spctl --assess --type open --context context:primary-signature -vv "$dmg" || true
# the app inside the image must still be intact
check="$(mktemp -d)"
hdiutil attach -nobrowse -readonly -mountpoint "$check" "$dmg" >/dev/null
codesign --verify --deep --strict "$check/GCLab.app" && echo "app in the dmg: signature ok"
hdiutil detach "$check" >/dev/null

tools/make-update.sh "$version" "$notes" ${@+"$@"}
out="dist/update-$version"
cp "$dmg" "$out/"
# fixed names for the README's download buttons (releases/latest/download/<name>)
cp "$dmg" "$out/GCLab-mac.dmg"
for f in ${@+"$@"}; do
  name="$(basename "$f")"
  case "$name" in *arm64*|*aarch64*) a="-arm64" ;; *) a="" ;; esac
  case "$name" in
    *-setup.exe) cp "$f" "$out/GCLab-windows$a-setup.exe" ;;
    *.AppImage) cp "$f" "$out/GCLab-linux$a.AppImage" ;;
    *.deb) cp "$f" "$out/GCLab-linux$a.deb" ;;
  esac
done
(cd "$out" && shasum -a 256 * | grep -v latest.json > SHA256SUMS.txt)
ls -l "$out"
echo "release files: $here/dist/update-$version"
