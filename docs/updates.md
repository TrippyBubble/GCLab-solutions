# App updates

GCLab updates itself through the Tauri updater plugin (`tauri-plugin-updater` 2.14). The app reads
`https://github.com/TrippyBubble/GCLab-solutions/releases/latest/download/latest.json`, which GitHub serves from the newest
non-draft, non-prerelease release of the public release repo. It checks a few seconds after start, every six hours
while open, and when the button beside the version (bottom of the left rail) is pressed. A found update is
downloaded only when the person presses it, and installed at "Restart", after open files are saved.

Every downloaded file is checked against the public key in `src-tauri/tauri.conf.json` (`plugins.updater.pubkey`)
before it is installed. A file signed with another key, or changed after signing, is refused.

## The update key (once)

```sh
tools/updater-key.sh   # run from the repository root
```

It runs `tauri signer generate -w ~/.tauri/gclab-updater.key` (asks for a password, which may be empty), copies the
public half to `src-tauri/updater.pub` and into `plugins.updater.pubkey`.

- `~/.tauri/gclab-updater.key` is the private key. It never goes into this folder, a repo, a chat or a cloud drive
  without encryption. Keep a copy offline (and its password, if one was set).
- If the private key is lost, installed copies can never be updated again: people would have to download a new
  build by hand, which carries a new public key.

## Each release

1. Raise the version in `src-tauri/tauri.conf.json` (`version`), the root `Cargo.toml`
   (`workspace.package.version`) and `package.json`. The updater only installs a higher version (semver).
2. Build the Windows installers (`GCLab_VERSION_x64-setup.exe`, `GCLab_VERSION_arm64-setup.exe`) and the Linux
   packages (`.AppImage` and `.deb`, x86-64 and arm64) from the same code, and put them in `dist/`.
3. On the Mac:

   ```sh
   tools/release-mac.sh N "What changed" dist/GCLab_VERSION_x64-setup.exe dist/GCLab_VERSION_arm64-setup.exe \
     dist/GCLab_VERSION_amd64.AppImage dist/GCLab_VERSION_amd64.deb \
     dist/GCLab_VERSION_aarch64.AppImage dist/GCLab_VERSION_arm64.deb
   ```

   It builds the app as a universal binary (Apple silicon and Intel; set `MAC_TARGET` for one architecture only),
   notarizes it, packs the dmg in the EnzyMed layout (`tools/dmg/`), notarizes and staples the dmg, then runs
   `tools/make-update.sh`. That script checks the app's version and that the key matches the public key in the
   config, signs the Mac archive, the Windows installers and the AppImages, and writes `latest.json`. A file
   whose name says `arm64` or `aarch64` is treated as ARM64. A `.deb` is copied but not signed, because it is
   updated by hand. Everything lands in `dist/update-VERSION/`, together with copies under the fixed names used by
   the README's download buttons (`GCLab-mac.dmg`, `GCLab-windows[-arm64]-setup.exe`,
   `GCLab-linux[-arm64].AppImage`, `GCLab-linux[-arm64].deb`) and `SHA256SUMS.txt`.
4. Create release `vVERSION` in TrippyBubble/GCLab-solutions and attach every file of `dist/update-VERSION/`.
   Installed copies see the update as soon as the release is published (not while it is a draft).

A platform whose file is left out is missing from `latest.json`: copies on that platform then find no update for
that version.

## Platform notes

- macOS: the update replaces `GCLab.app` in place. If the app sits where the user cannot write, macOS asks for an
  administrator password. The archive is made from the notarized, stapled app.
- Windows: the installer is not Authenticode-signed. The updater does not need that (it checks its own signature),
  but antivirus heuristics may still flag or hold an unsigned installer. Installing closes GCLab; the installer
  runs in passive mode (progress bar only) and starts GCLab again.
- Copies installed before updates were added (1.0.0) cannot update themselves: install the first updating version
  by hand once.
