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
cd GCLab && tools/updater-key.sh
```

It runs `tauri signer generate -w ~/.tauri/gclab-updater.key` (asks for a password, which may be empty), copies the
public half to `src-tauri/updater.pub` and into `plugins.updater.pubkey`.

- `~/.tauri/gclab-updater.key` is the private key. It never goes into this folder, a repo, a chat or a cloud drive
  without encryption. Keep a copy offline (and its password, if one was set).
- If the private key is lost, installed copies can never be updated again: people would have to download a new
  build by hand, which carries a new public key.

## Each release

1. Raise the version in `src-tauri/tauri.conf.json` (`version`) and in the root `Cargo.toml`
   (`workspace.package.version`). The updater only installs a higher version (semver).
2. Windows: build the NSIS installer (`GCLab_VERSION_x64-setup.exe`) from the same code.
3. On the Mac, `tools/release-mac.sh N path/to/exe "What changed"` does steps 3 and 4 in one go: notarized app,
   notarized dmg, update files. Or by hand: build and notarize (`NOTARIZE=1 … tools/build-mac.sh N`), make the dmg,
4. then:

   ```sh
   tools/make-update.sh 1.0.1 path/to/GCLab_1.0.1_x64-setup.exe "What changed"
   ```

   It checks that the built app has that version and that the key matches the public key in the config, then
   writes `dist/update-1.0.1/`: `GCLab_1.0.1_aarch64.app.tar.gz`, the Windows installer and `latest.json` with
   both signatures.
5. Create release `v1.0.1` in TrippyBubble/GCLab-solutions and attach the dmg plus every file of `dist/update-1.0.1/`.
   Installed copies see the update as soon as the release is published (not while it is a draft).

Leaving out the Windows installer writes a `latest.json` without Windows: Windows copies then find no update for
that version.

## Platform notes

- macOS: the update replaces `GCLab.app` in place. If the app sits where the user cannot write, macOS asks for an
  administrator password. The archive is made from the notarized, stapled app.
- Windows: the installer is not Authenticode-signed. The updater does not need that (it checks its own signature),
  but antivirus heuristics may still flag or hold an unsigned installer. Installing closes GCLab; the installer
  runs in passive mode (progress bar only) and starts GCLab again.
- Copies installed before updates were added (1.0.0) cannot update themselves: install the first updating version
  by hand once.
