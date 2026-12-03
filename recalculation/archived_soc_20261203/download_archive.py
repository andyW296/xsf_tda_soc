"""Fetch and verify the Git LFS objects authorized over standard input."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import time
import urllib.error
import urllib.request
import sys

root = Path(__file__).resolve().parent

def fetch(item):
    destination = root / item["name"]
    if destination.exists() and destination.stat().st_size == item["size"]:
        with destination.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() == item["oid"]:
                return
    pending = destination.with_suffix(destination.suffix + ".download")
    action = item["actions"]["download"]
    for attempt in range(3):
        headers = dict(action.get("header", {}))
        previous = pending.stat().st_size if pending.exists() else 0
        if previous:
            headers["Range"] = f"bytes={previous}-"
        req = urllib.request.Request(action["href"], headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=100) as source:
                mode = "ab" if previous and source.status == 206 else "wb"
                with pending.open(mode) as output:
                    while chunk := source.read(4 * 1024 * 1024):
                        output.write(chunk)
            assert pending.stat().st_size == item["size"], destination.name
            with pending.open("rb") as stream:
                assert hashlib.file_digest(stream, "sha256").hexdigest() == item["oid"]
            pending.replace(destination)
            print(item["name"], item["size"], item["oid"], flush=True)
            return
        except (OSError, urllib.error.URLError) as exc:
            if attempt == 2:
                raise RuntimeError(f"{item['name']}: {type(exc).__name__}") from None
            time.sleep(4 * (attempt + 1))

objects = json.load(sys.stdin)
with ThreadPoolExecutor(max_workers=4) as pool:
    for _ in pool.map(fetch, objects):
        pass
