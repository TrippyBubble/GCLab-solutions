#!/usr/bin/env python3
"""Attach the installers of a GCLab release to its Zenodo version.

Zenodo's GitHub integration archives each release as a new version of the GCLab record, with
the source archive only. This script waits for that version, unlocks its files (Zenodo lets the
owner change the files of a version within 30 days of publishing), uploads the given files next
to the source archive and publishes the version again. Its DOI does not change.

Usage: zenodo_publish.py TAG FILE... [--draft-only]

The token is read from ZENODO_TOKEN (a Zenodo personal token with deposit:write and
deposit:actions). With --draft-only the files are uploaded but the edit is left unpublished,
to be checked and published on zenodo.org. Uses only the Python standard library.
"""

import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

API = os.environ.get("ZENODO_API", "https://zenodo.org/api")
CONCEPT = os.environ.get("ZENODO_CONCEPT", "25375704")
WAIT_MINUTES = int(os.environ.get("ZENODO_WAIT_MINUTES", "30"))


class HTTPFail(Exception):
    def __init__(self, code, text):
        super().__init__(f"{code}: {text}")
        self.code = code


def request(method, path, token, body=None, data=None, length=None, ctype="application/json"):
    url = path if path.startswith("http") else API + path
    headers = {"Authorization": f"Bearer {token}", "Accept": "application/json"}
    if body is not None:
        data = json.dumps(body).encode()
    if data is not None:
        headers["Content-Type"] = ctype
        if length is not None:
            headers["Content-Length"] = str(length)
    req = urllib.request.Request(url, data=data, method=method, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=1800) as resp:
            raw = resp.read()
    except urllib.error.HTTPError as err:
        raise HTTPFail(err.code, f"{method} {url} -> {err.read().decode(errors='replace')[:2000]}")
    return json.loads(raw) if raw else {}


def find_version(tag, token):
    """The record id of the version Zenodo made for this tag, waiting for it if needed."""
    query = urllib.parse.urlencode({"q": f"conceptrecid:{CONCEPT}", "all_versions": "true",
                                    "sort": "newest", "size": 50})
    deadline = time.time() + WAIT_MINUTES * 60
    while True:
        hits = request("GET", f"/records?{query}", token)["hits"]["hits"]
        for hit in hits:
            if hit["metadata"].get("version") == tag:
                return hit["id"]
        if time.time() > deadline:
            sys.exit(f"no Zenodo version {tag} after {WAIT_MINUTES} min: is the GitHub integration on?")
        print(f"waiting for Zenodo to archive {tag} ...")
        time.sleep(60)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    draft_only = "--draft-only" in sys.argv
    if len(args) < 2:
        sys.exit(__doc__)
    tag, files = args[0], args[1:]
    token = os.environ.get("ZENODO_TOKEN")
    if not token:
        sys.exit("ZENODO_TOKEN is not set")
    for path in files:
        if not os.path.isfile(path):
            sys.exit(f"missing file: {path}")

    rid = find_version(tag, token)
    print(f"Zenodo version {tag}: record {rid}")

    # Open an edit of the published version first: the unlock applies to that edit.
    request("POST", f"/records/{rid}/draft", token)
    try:
        request("POST", f"/records/{rid}/file-modification", token, body={})  # needs a JSON body
        print("files unlocked")
    except HTTPFail as err:
        # Already unlocked by an earlier run of this edit is fine; anything else is not.
        print(f"unlock answered {err}")

    present = {e["key"] for e in request("GET", f"/records/{rid}/draft/files", token).get("entries", [])}
    for path in files:
        key = os.path.basename(path)
        if key in present:
            print(f"{key} is already there")
            continue
        size = os.path.getsize(path)
        q = urllib.parse.quote(key)
        request("POST", f"/records/{rid}/draft/files", token, body=[{"key": key}])
        with open(path, "rb") as fh:
            request("PUT", f"/records/{rid}/draft/files/{q}/content", token,
                    data=fh, length=size, ctype="application/octet-stream")
        done = request("POST", f"/records/{rid}/draft/files/{q}/commit", token)
        print(f"uploaded {key} ({size:,} bytes, {done.get('checksum')})")

    if draft_only:
        print(f"left unpublished: https://zenodo.org/uploads/{rid}")
        return
    request("POST", f"/records/{rid}/draft/actions/publish", token)
    print(f"published: https://zenodo.org/records/{rid}")


if __name__ == "__main__":
    main()
