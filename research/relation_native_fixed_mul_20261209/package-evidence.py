"""Lossless metadata/raw custody only; never run or compare mathematical work."""
from pathlib import Path
import gzip
import hashlib
import json
import lzma
import stat
import tarfile

s = Path(__file__).resolve().parent
archive = s / "generated-evidence.tar.xz"
index = s / "DATA_INDEX.jsonl.gz"
assert not archive.exists() and not index.exists()
files = sorted(
    p for p in s.rglob("*")
    if p.is_file() and (
        "raw" in p.relative_to(s).parts
        or p.relative_to(s).as_posix() in {
            "RESIDENCY.json", "CACHE_ADVICE.json",
            "cold-build/CACHE_ADVICE_PREBUILD.json",
        }
    )
)

def digest(stream):
    h = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        h.update(block)
    return h.hexdigest()

rows = []
with lzma.open(archive, "xb", preset=6) as compressed:
    with tarfile.open(fileobj=compressed, mode="w|", format=tarfile.GNU_FORMAT) as tar:
        for p in files:
            assert not p.is_symlink()
            info = tar.gettarinfo(str(p), p.relative_to(s).as_posix())
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            info.mtime = 1796774400  # 2026-12-09 00:00:00 UTC
            with p.open("rb") as f:
                sha = digest(f)
            rows.append({"path": info.name, "bytes": info.size,
                         "mode": stat.S_IMODE(p.stat().st_mode), "sha256": sha})
            with p.open("rb") as f:
                tar.addfile(info, f)
with index.open("xb") as raw:
    with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n").encode())
with tarfile.open(archive, "r:xz") as tar:
    members = tar.getmembers()
    assert [m.name for m in members] == [r["path"] for r in rows]
    for member, row, p in zip(members, rows, files):
        assert member.isfile() and member.size == row["bytes"]
        assert member.mode == row["mode"]
        assert digest(tar.extractfile(member)) == row["sha256"]
        with p.open("rb") as f:
            assert digest(f) == row["sha256"]
with archive.open("rb") as f:
    sha = digest(f)
(s / "generated-evidence.tar.xz.sha256").write_text(f"{sha}  generated-evidence.tar.xz\n")
(s / "ARCHIVE.json").write_text(json.dumps({
    "schema": "native-fixed-incomplete-generated-custody/v1",
    "archive": archive.name, "sha256": sha, "bytes": archive.stat().st_size,
    "literal_files": len(rows), "literal_bytes": sum(r["bytes"] for r in rows),
    "all_members_literal_hash_size_mode_readback": True,
    "residency_truncated_bytes_retained_exactly": True,
    "external_partial_compiler_objects": "hash-pinned in both PARTIAL_CODEGEN records; retained in original targets, never linked",
    "mathematical_or_application_qualification": False,
}, indent=2) + "\n")
print("Archive readback:", len(rows), "literal files;", archive.stat().st_size, "compressed bytes")
