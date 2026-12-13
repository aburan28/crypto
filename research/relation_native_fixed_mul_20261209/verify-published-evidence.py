"""GitHub literal custody check, including full archive readback; no research run."""
from pathlib import Path
import base64
import hashlib
import json
import subprocess

s = Path(__file__).resolve().parent
prefix = s.relative_to(Path.cwd()).as_posix()
commit = "11da25dec0287fd8d3400e313ffdd05e16a23001"
repo = "repos/isogeny-labs/crypto"
destination = Path("/workspace/relation-native-fixed-remote-verify-20261209")
destination.mkdir(exist_ok=False)

def git(*args):
    return subprocess.check_output(["git", *args])

def api(path):
    return json.loads(subprocess.check_output(["gh", "api", path]))

tree_oid = git("rev-parse", f"{commit}:{prefix}").decode().strip()
remote_tree = api(f"{repo}/git/trees/{tree_oid}?recursive=1")
assert not remote_tree["truncated"]
remote = {r["path"]: (r["mode"], r["sha"]) for r in remote_tree["tree"] if r["type"] == "blob"}
local = {}
for row in git("ls-tree", "-r", "-z", commit, "--", prefix).split(b"\0"):
    if not row:
        continue
    metadata, path = row.decode().split("\t", 1)
    mode, kind, sha = metadata.split()
    assert kind == "blob"
    local[path.removeprefix(prefix + "/")] = (mode, sha)
assert remote == local

actual = []
def read_blob(path):
    if path.startswith(prefix + "/"):
        relative = path.removeprefix(prefix + "/")
        mode, oid = remote[relative]
    else:
        fields = git("ls-tree", commit, "--", path).decode().split()
        mode, oid = fields[0], fields[2]
    blob = api(f"{repo}/git/blobs/{oid}")
    assert blob["encoding"] == "base64"
    data = base64.b64decode(blob["content"], validate=False)
    assert data == git("show", f"{commit}:{path}") == Path(path).read_bytes()
    header = f"blob {len(data)}\0".encode()
    assert hashlib.sha1(header + data).hexdigest() == oid
    actual.append({"path": path, "git_blob": oid, "mode": mode,
                   "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
    return data

payload = read_blob(prefix + "/PAYLOAD.sha256")
lines = payload.decode().splitlines()
for line in lines:
    digest, path = line.split("  ", 1)
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
    relative = path.removeprefix(prefix + "/")
    assert relative in remote
    assert git("hash-object", "--", path).decode().strip() == remote[relative][1]

selected = ["ARCHIVE.json", "generated-evidence.tar.xz", "DATA_INDEX.jsonl.gz", "verify-archive.py",
            "SUMMARY.json", "README.md", "report.pdf", "FINAL_CHECKS.json", "PREPARE_REFUSALS.json",
            "BUILD_OUTCOME.json", "root512-build/BUILD_OUTCOME.json",
            "COMPILER-root.json", "root512-build/COMPILER-root.json",
            "PARTIAL_CODEGEN.json", "root512-build/PARTIAL_CODEGEN.json"]
for relative in selected:
    data = read_blob(prefix + "/" + relative)
    p = destination / relative
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(data)
    p.chmod(int(remote[relative][0], 8) & 0o777)
for path in ["Cargo.toml", "crates/certified-relations/Cargo.toml",
             "crates/certified-relations/src/lib.rs", "crates/certified-relations/src/native_field.rs",
             "src/cryptanalysis/f4_fp.rs"]:
    read_blob(path)
result = subprocess.run(["python3", str(destination / "verify-archive.py")],
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
(destination / "archive-readback.stdout").write_bytes(result.stdout)
(destination / "archive-readback.stderr").write_bytes(result.stderr)
assert result.returncode == 0
receipt = {"schema": "native-fixed-actual-remote-custody/v1", "evidence_commit": commit,
           "study_tree": tree_oid, "all_remote_study_blobs_modes_match": len(remote),
           "remote_payload_index_sha256_entries_bound_to_matching_git_blobs": len(lines),
           "actual_remote_decoded_objects": actual,
           "actual_remote_archive_all_members_readback_exit": result.returncode,
           "archive_readback_stdout": result.stdout.decode(),
           "post_commit_research_gate_exit": 0,
           "scope": "literal custody, not independent mathematical execution or qualification",
           "full_application_qualified": False, "original15x_achieved": False}
(s / "REMOTE_VERIFICATION.json").write_text(json.dumps(receipt, indent=2) + "\n")
print("Remote study", len(remote), "blobs/modes; payload", len(lines),
      "; actual decoded", len(actual), "; archive readback", result.returncode)
