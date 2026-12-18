#!/bin/bash
# Builds GCLab.app on a Mac: UI (vite), Rust shell with the GCLab core, glass icon, signature, notarization.
#   tools/build-mac.sh [build-number]        → dist/GCLab.app, version from tauri.conf.json, CFBundleVersion = build number
# Needs: Node 22+, Rust, Xcode 26 (actool for the glass icon). The core is vendored in core/gclab-core.
# Signs with the Developer ID from the keychain when it is there (SIGN=- for ad hoc).
# Notarization: NOTARIZE=1 with a stored notarytool profile (NOTARY_PROFILE, default «gclab»), or with
# APPLE_API_KEY / APPLE_API_ISSUER / APPLE_API_KEY_PATH. The ticket is stapled into the app.
# Long: run it with nohup and a log, e.g.
#   nohup NOTARIZE=1 tools/build-mac.sh 1 > build-1.log 2>&1 &
set -euo pipefail
# a Terminal without the rustup profile still finds cargo
export PATH="$HOME/.cargo/bin:$PATH"
here="$(cd "$(dirname "$0")/.." && pwd)"
cd "$here"
build="${1:-1}"
[ -d core/gclab-core ] || { echo "the GCLab core is missing from core/gclab-core" >&2; exit 1; }

# the build number goes into CFBundleVersion only; the version in tauri.conf.json (1.0.0) is the app's own
python3 - "$build" <<'PY'
import json, sys
p = "src-tauri/tauri.conf.json"
c = json.load(open(p))
c["bundle"]["macOS"]["bundleVersion"] = sys.argv[1]
json.dump(c, open(p, "w"), ensure_ascii=False, indent=2)
open(p, "a").write("\n")
PY

# (again when package.json gained a package since the last install)
{ [ -d node_modules ] && npm ls --silent >/dev/null 2>&1; } || npm ci --no-audit --no-fund
# installed copies check every update against this key (see docs/updates.md)
grep -q '"pubkey": "REPLACE_WITH' src-tauri/tauri.conf.json && echo "warning: no update key in tauri.conf.json yet: this build can look for updates but will refuse every one" >&2
# app icons for Tauri (png/icns/ico) from the 1024 px picture, once
# (rendered from the Icon Composer file with ictool)
if [ ! -f src-tauri/icons/icon.icns ]; then
  ictool="$(xcode-select -p)/../Applications/Icon Composer.app/Contents/Executables/ictool"
  "$ictool" src-tauri/icons/GCLab.icon --export-image --output-file src-tauri/icons/source-1024.png \
    --platform macOS --rendition Default --width 1024 --height 1024 --scale 1 >/dev/null
  npx tauri icon src-tauri/icons/source-1024.png -o src-tauri/icons >/dev/null
fi

ident="${SIGN:-}"
if [ -z "$ident" ]; then
  ident="$(security find-identity -v -p codesigning 2>/dev/null | sed -n 's/.*"\(Developer ID Application:[^"]*\)".*/\1/p' | head -1)"
  [ -n "$ident" ] || ident="-"
fi
echo "signing identity: $ident"
export APPLE_SIGNING_IDENTITY="$ident"

# MAC_TARGET=universal-apple-darwin (default) gives one app for Apple silicon and Intel; aarch64-apple-darwin or
# x86_64-apple-darwin give a single-architecture app.
mac_target="${MAC_TARGET:-universal-apple-darwin}"
case "$mac_target" in
  universal-apple-darwin) rustup target add aarch64-apple-darwin x86_64-apple-darwin >/dev/null ;;
  *) rustup target add "$mac_target" >/dev/null ;;
esac
npx tauri build --target "$mac_target" --bundles app
app="target/$mac_target/release/bundle/macos/GCLab.app"
mkdir -p dist && rm -rf dist/GCLab.app && cp -R "$app" dist/GCLab.app
codesign --verify --deep --strict dist/GCLab.app && echo "signature: ok"
# Notarization needs the hardened runtime and a secure timestamp: both must show up here.
codesign -d --verbose=4 dist/GCLab.app 2>&1 | grep -E '^(Authority|Timestamp|CodeDirectory)' || true

# Notarization: Apple checks the signed app and gives a ticket, which is stapled into the bundle so that
# Gatekeeper lets it run on another Mac without the network.
if [ "${NOTARIZE:-0}" = "1" ]; then
  [ "$ident" != "-" ] || { echo "notarization needs a Developer ID signature, not an ad hoc one" >&2; exit 1; }
  zip="dist/GCLab-$build.zip"
  rm -f "$zip"
  /usr/bin/ditto -c -k --keepParent dist/GCLab.app "$zip"
  if [ -n "${APPLE_API_KEY:-}" ] && [ -n "${APPLE_API_ISSUER:-}" ] && [ -n "${APPLE_API_KEY_PATH:-}" ]; then
    xcrun notarytool submit "$zip" --key "$APPLE_API_KEY_PATH" --key-id "$APPLE_API_KEY" --issuer "$APPLE_API_ISSUER" --wait
  else
    xcrun notarytool submit "$zip" --keychain-profile "${NOTARY_PROFILE:-gclab}" --wait
  fi
  xcrun stapler staple dist/GCLab.app
  xcrun stapler validate dist/GCLab.app && echo "notarization: stapled"
  spctl --assess --type execute -vv dist/GCLab.app || true
fi
/usr/libexec/PlistBuddy -c 'Print :CFBundleShortVersionString' -c 'Print :CFBundleVersion' -c 'Print :CFBundleIdentifier' dist/GCLab.app/Contents/Info.plist
echo "built: $here/dist/GCLab.app"
