#!/bin/bash
# The macOS side of a release, gentle on the machine (4 build jobs, low priority):
#   tools/release-mac.sh BUILD [windows-setup.exe] [notes] [linux.AppImage] [linux.deb]
# 1. builds dist/GCLab.app with tools/build-mac.sh BUILD, notarized (needs APPLE_API_KEY, APPLE_API_ISSUER,
#    APPLE_API_KEY_PATH or a notarytool profile),
# 2. packs dist/GCLab-VERSION.dmg (app + Applications link), signs, notarizes and staples it,
# 3. runs tools/make-update.sh VERSION for the update files (asks the update key's password).
# Uploads nothing.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
here="$(cd "$(dirname "$0")/.." && pwd)"
cd "$here"
build="${1:?usage: tools/release-mac.sh BUILD [windows-setup.exe] [notes]}"
exe="${2:-}"
version="$(python3 -c 'import json;print(json.load(open("src-tauri/tauri.conf.json"))["version"])')"
notes="${3:-GCLab $version}"
appimage="${4:-}"
deb="${5:-}"
[ -z "$deb" ] || [ -f "$deb" ] || { echo "no such file: $deb" >&2; exit 1; }
grep -q '"pubkey": "REPLACE_WITH' src-tauri/tauri.conf.json && { echo "no update key yet: run tools/updater-key.sh first" >&2; exit 1; }
[ -f "${TAURI_SIGNING_PRIVATE_KEY_PATH:-$HOME/.tauri/gclab-updater.key}" ] || { echo "update key missing: run tools/updater-key.sh first" >&2; exit 1; }

export CARGO_BUILD_JOBS="${CARGO_BUILD_JOBS:-4}"
NOTARIZE=1 nice -n 10 tools/build-mac.sh "$build" 2>&1 | tee "build-$version-$build.log"

ident="$(security find-identity -v -p codesigning | sed -n 's/.*"\(Developer ID Application:[^"]*\)".*/\1/p' | head -1)"
[ -n "$ident" ] || { echo "no Developer ID Application identity in the keychain" >&2; exit 1; }
dmg="dist/GCLab-$version.dmg"
stage="$(mktemp -d)"
cp -R dist/GCLab.app "$stage/"
ln -s /Applications "$stage/Applications"
rm -f "$dmg"
hdiutil create -volname GCLab -srcfolder "$stage" -ov -format UDZO "$dmg"
rm -rf "$stage"
codesign --sign "$ident" --timestamp "$dmg"
if [ -n "${APPLE_API_KEY:-}" ] && [ -n "${APPLE_API_ISSUER:-}" ] && [ -n "${APPLE_API_KEY_PATH:-}" ]; then
  xcrun notarytool submit "$dmg" --key "$APPLE_API_KEY_PATH" --key-id "$APPLE_API_KEY" --issuer "$APPLE_API_ISSUER" --wait
else
  xcrun notarytool submit "$dmg" --keychain-profile "${NOTARY_PROFILE:-gclab}" --wait
fi
xcrun stapler staple "$dmg"
spctl --assess --type open --context context:primary-signature -vv "$dmg" || true
shasum -a 256 "$dmg"

tools/make-update.sh "$version" "$exe" "$notes" "$appimage"
out="dist/update-$version"
cp "$dmg" "$out/"
[ -z "$deb" ] || cp "$deb" "$out/"
# fixed names for the README's download buttons (releases/latest/download/<name>)
cp "$dmg" "$out/GCLab-mac.dmg"
[ -z "$exe" ] || cp "$exe" "$out/GCLab-windows-setup.exe"
[ -z "$appimage" ] || cp "$appimage" "$out/GCLab-linux.AppImage"
[ -z "$deb" ] || cp "$deb" "$out/GCLab-linux.deb"
(cd "$out" && shasum -a 256 * | grep -v latest.json > SHA256SUMS.txt)
ls -l "$out"
echo "release files: $here/dist/update-$version"
