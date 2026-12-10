"""Read every archived byte and mode against its committed index; no extraction."""
from pathlib import Path
import gzip
import hashlib
import json
import tarfile

s = Path(__file__).resolve().parent
record = json.loads((s / "ARCHIVE.json").read_text())
archive = s / record["archive"]
def digest(f):
    h = hashlib.sha256()
    for block in iter(lambda: f.read(1024 * 1024), b""):
        h.update(block)
    return h.hexdigest()
with archive.open("rb") as f:
    assert digest(f) == record["sha256"]
with gzip.open(s / "DATA_INDEX.jsonl.gz", "rt") as f:
    rows = [json.loads(line) for line in f]
with tarfile.open(archive, "r:xz") as tar:
    members = tar.getmembers()
    assert [m.name for m in members] == [r["path"] for r in rows]
    assert len(rows) == record["literal_files"]
    for member, row in zip(members, rows):
        assert member.isfile() and member.size == row["bytes"] and member.mode == row["mode"]
        assert not Path(member.name).is_absolute() and ".." not in Path(member.name).parts
        assert digest(tar.extractfile(member)) == row["sha256"]
print("PASS:", len(rows), "literal archive members, bytes and modes")
