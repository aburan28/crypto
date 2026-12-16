"""Pack and read back literal artifact bytes/modes; no research computation."""
from pathlib import Path
import hashlib
import json
import stat
import tarfile

q = Path(__file__).resolve().parent
repo = q.parents[2]
archive = q / "generated-evidence.tar.xz"
index = q / "ARCHIVE_GENERATED.json"
assert not archive.exists() and not index.exists()


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


roots = {
    "raw": q / "raw",
    "full-codegen-raw": q / "full-codegen/raw",
    "caller": Path("/workspace/relation-frontier-call-qualification-20261215"),
}
for lane in ["original", "pairgraph", "heap", "lazy"]:
    roots["native-" + lane] = Path(
        f"/workspace/relation-native-fixed-native-{lane}-20261209"
    )
entries = {}
for prefix, root in roots.items():
    assert root.is_dir()
    for path in sorted(root.rglob("*")):
        assert not path.is_symlink()
        if path.is_file():
            entries["evidence/" + prefix + "/" + str(path.relative_to(root))] = path

# Preserve every individually frozen reference/proof/basis artifact, not just
# the six original.json inputs. These are literal custody checks only.
for line in (q / "PRECALL_INPUTS.sha256").read_text().splitlines():
    expected, relative = line.split("  ", 1)
    path = repo / relative
    assert not path.is_symlink() and sha(path) == expected
    entries["evidence/fixed-inputs/" + relative] = path

records = []
with tarfile.open(archive, "w:xz", format=tarfile.GNU_FORMAT, preset=6) as output:
    for member, path in sorted(entries.items()):
        before = path.stat()
        record = {
            "source": str(path), "member": member,
            "bytes": before.st_size, "mode": stat.S_IMODE(before.st_mode),
            "sha256": sha(path),
        }
        info = tarfile.TarInfo(member)
        info.size = record["bytes"]
        info.mode = record["mode"]
        info.mtime = 1797292800  # 2026-12-15 00:00:00 UTC
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        with path.open("rb") as stream:
            output.addfile(info, stream)
        assert path.stat().st_size == before.st_size and sha(path) == record["sha256"]
        records.append(record)

with tarfile.open(archive, "r:xz") as packed:
    members = packed.getmembers()
    assert len(members) == len(records)
    for member, record in zip(members, records):
        assert member.isfile() and member.name == record["member"]
        assert member.size == record["bytes"] and member.mode == record["mode"]
        h = hashlib.sha256()
        stream = packed.extractfile(member)
        assert stream is not None
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
        assert h.hexdigest() == record["sha256"]

digest = sha(archive)
index.open("x").write(json.dumps({
    "schema": "literal-frontier-artifact-archive/v1",
    "archive": archive.name, "sha256": digest,
    "bytes": archive.stat().st_size, "literal_file_count": len(records),
    "all_members_hash_size_mode_readback": True,
    "fixed_mtime": 1797292800, "format": "GNU tar / xz preset6 single thread",
    "no_machine_artifacts_embedded": True, "files": records,
}, indent=2) + "\n")
(q / "generated-evidence.tar.xz.sha256").open("x").write(
    digest + "  generated-evidence.tar.xz\n"
)
print(f"Read back {len(records)} literal files, {archive.stat().st_size} archive bytes")
