#!/usr/bin/env python3
"""Metadata-only archive byte/mode restore. Does not execute restored programs."""
import base64
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile

index_path, destination = map(Path, sys.argv[1:])
index = json.loads(index_path.read_text())
if destination.exists():
    raise RuntimeError("fresh destination required")
payload = bytearray()
for part in index["parts"]:
    name = part["file"]
    if Path(name).name != name:
        raise RuntimeError("part path")
    data = (index_path.parent / name).read_bytes()
    if len(data) != part["bytes"] or hashlib.sha256(data).hexdigest() != part["sha256"]:
        raise RuntimeError("encoded part mismatch")
    payload.extend(base64.b85decode(data.strip()))
    if len(payload) > 16 << 20:
        raise RuntimeError("compressed archive bound")
if len(payload) != index["archive_bytes"] or hashlib.sha256(payload).hexdigest() != index["archive_sha256"]:
    raise RuntimeError("archive mismatch")
destination.mkdir()
with tarfile.open(fileobj=io.BytesIO(payload), mode="r:xz") as archive:
    entries = archive.getmembers()
    if len(entries) > 4096 or sum(entry.size for entry in entries) > 64 << 20:
        raise RuntimeError("logical archive bound")
    names = set()
    for entry in entries:
        name = Path(entry.name)
        if not entry.isfile() or name.is_absolute() or ".." in name.parts or entry.name in names:
            raise RuntimeError("unsafe or duplicate archive member")
        names.add(entry.name)
        target = destination / name
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as output:
            output.write(archive.extractfile(entry).read())
        target.chmod(entry.mode)
manifest = json.loads((destination / "FILE_MANIFEST_V1.json").read_text())
expected = {row["path"] for row in manifest["files"]} | {"FILE_MANIFEST_V1.json"}
actual = {str(path.relative_to(destination)) for path in destination.rglob("*") if path.is_file()}
if actual != expected:
    raise RuntimeError("literal file roster")
for row in manifest["files"]:
    path = destination / row["path"]
    data = path.read_bytes()
    if (len(data), hashlib.sha256(data).hexdigest(), path.stat().st_mode & 0o7777) != (row["bytes"], row["sha256"], row["mode"]):
        raise RuntimeError("restored bytes/modes mismatch: " + row["path"])
print(json.dumps({"all_files_bytes_modes_exact": True, "files": len(actual),
                  "archive_bytes": len(payload), "archive_sha256": index["archive_sha256"],
                  "restored_programs_executed": 0}))
