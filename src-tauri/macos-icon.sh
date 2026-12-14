#!/bin/bash
# Compiles the Icon Composer icon (icons/GCLab.icon) into Assets.car, so
# macOS 26 draws it as Liquid Glass with its dark and tinted looks.
# Runs before Tauri bundles the app (beforeBundleCommand);
# the .icns from `tauri icon` stays as the fallback for older systems.
# Needs Xcode 26 (actool). Does nothing on other platforms.
set -e
[ "${TAURI_ENV_PLATFORM:-$(uname -s | tr A-Z a-z)}" = "darwin" ] || exit 0
here="$(cd "$(dirname "$0")" && pwd)"
out="$here/gen/icon"
rm -rf "$out" && mkdir -p "$out"
# absolute paths: actool hands the work to a shared daemon with its own working folder
xcrun actool "$here/icons/GCLab.icon" --compile "$out" --platform macosx --target-device mac \
    --minimum-deployment-target 26.0 --app-icon GCLab --include-all-app-icons \
    --output-partial-info-plist "$out/partial.plist" >/dev/null
[ -f "$out/Assets.car" ] || { echo "actool did not write Assets.car (Xcode 26 is needed for the glass icon)" >&2; exit 1; }
