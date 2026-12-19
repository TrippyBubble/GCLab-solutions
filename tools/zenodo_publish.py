#!/usr/bin/env python3
"""Publish a GCLab release on Zenodo as a new version of the concept record.

Each version on Zenodo then carries both the source archive and the ready-made installers,
instead of the source-only archive that Zenodo's GitHub integration makes.

Usage: zenodo_publish.py TAG FILE... [--draft-only]

The metadata comes from .zenodo.json in the repository root; the version is the tag, the
publication date is today, and a link to the tag's source tree is added. The token is read
from the ZENODO_TOKEN environment variable (scopes deposit:write and deposit:actions).
Uses only the Python standard library.
"""

import datetime
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

API = os.environ.get("ZENODO_API", "https://zenodo.org/api")
CONCEPT = os.environ.get("ZENODO_CONCEPT", "25375704")
REPO = "https://github.com/TrippyBubble/GCLab-solutions"


def request(method, url, token, body=None, data=None, length=None, ctype="application/json"):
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
        sys.exit(f"{method} {url} -> {err.code}: {err.read().decode(errors='replace')[:2000]}")
    return json.loads(raw) if raw else {}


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

    with open(".zenodo.json", encoding="utf-8") as fh:
        meta = json.load(fh)
    meta["version"] = tag
    meta["publication_date"] = datetime.date.today().isoformat()
    related = [r for r in meta.get("related_identifiers", []) if "/tree/" not in r["identifier"]]
    related.insert(0, {"identifier": f"{REPO}/tree/{tag}", "relation": "isSupplementTo",
                       "resource_type": "software", "scheme": "url"})
    meta["related_identifiers"] = related

    # The newest published version of the concept record is the base of the new one.
    latest = request("GET", f"{API}/records/{CONCEPT}/versions/latest", token)
    base_id = latest["id"]
    print(f"newest published version: {base_id} ({latest['metadata'].get('version')})")

    new = request("POST", f"{API}/deposit/depositions/{base_id}/actions/newversion", token)
    draft_url = new["links"]["latest_draft"]
    draft = request("GET", draft_url, token)
    dep_id = draft["id"]
    print(f"draft: {dep_id}")

    # A new version may start with the previous version's files: drop them.
    for f in draft.get("files", []):
        request("DELETE", f"{API}/deposit/depositions/{dep_id}/files/{f['id']}", token)
        print(f"removed inherited file {f.get('filename')}")

    request("PUT", f"{API}/deposit/depositions/{dep_id}", token, body={"metadata": meta})
    print("metadata set")

    bucket = draft["links"]["bucket"]
    for path in files:
        name = os.path.basename(path)
        size = os.path.getsize(path)
        with open(path, "rb") as fh:
            res = request("PUT", f"{bucket}/{urllib.parse.quote(name)}", token,
                          data=fh, length=size, ctype="application/octet-stream")
        print(f"uploaded {name} ({size:,} bytes, {res.get('checksum')})")

    if draft_only:
        print(f"left as a draft: https://zenodo.org/uploads/{dep_id}")
        return
    done = request("POST", f"{API}/deposit/depositions/{dep_id}/actions/publish", token)
    print(f"published: {done.get('doi')} https://zenodo.org/records/{done.get('id')}")


if __name__ == "__main__":
    main()
