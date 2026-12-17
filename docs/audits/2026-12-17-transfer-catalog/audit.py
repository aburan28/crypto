"""Read-only producer and snapshot comparisons for the December 2026 catalog audit."""
import argparse
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
REPORT = Path(__file__).with_name("report.json")
ODD = "docs/curves/odd-subgroup-transfer-certificates.json"
BINARY = "docs/curves/binary-subgroup-transfer-certificates.json"
RECEIPT = ("research/curve_transfer_infrastructure_20261118/"
           "binary-transfer-catalog-source-replay-58296230.json")
VERIFIER = "scripts/verify_binary_transfer_source.mjs"
WORKFLOW = ".github/workflows/curve-covers.yml"
PROOF = "research/chained_jacobian_transfers_20261110/lean/ChainTransfer.lean"
SNAPSHOTS = {
    "parent": "6b3239984c986b7db2a6b8d9d4aecb9c1a82b0b8",
    "manifest_change": "99ed7e831d12c38ec1180f5541c53f1bd41c26d5",
    "earlier_main": "e68c8b9ad9e1a846713adb295b35a5d81b35d44d",
    "pr8349": "111f23620dc3b898b8c330955e8db1bf95dc3fd0",
    "dec17_main": "aee83dcb67c7676a1df20f464176e76f2108e0b9",
}
CENSUS_BASE = "4213958cfb5893ed336777aae8a00efc0b891f30"
CENSUS_HEAD = "082e3a8c4f002cef25b1d9ac5dadecc18c0902ea"
# SHA-256 of the reviewed ordered paths joined with LF, without a final LF.
# Do not let a catalog decide which files are trusted or omit a stale row.
PATH_PINS = {
    "binary": (21, "07248522f2a6e901ebef484dceb277548b95a9695d04f2b471de612b8d87a2ec"),
    "odd": (33, "f313f9ce479d29e0d7f813bb86999b99dd9c73c689d78679352a2991966e7d69"),
}
ENCODING = {
    "odd": ("for each listed UTF-8 source in order: "
            "u64be(len(path_bytes))||path_bytes||u64be(len(content_bytes))||content_bytes"),
    "binary": ("u64be(path_utf8_bytes)||path_utf8||u64be(content_utf8_bytes)||content_utf8, "
               "repeated in source-path order"),
}
BINARY_CHECKS = {
    "corpus_schema_and_producer_metadata_valid", "commit_object_resolved",
    "producer_source_path_list_matches_verifier", "all_source_blobs_utf8",
    "individual_source_hashes_computed", "framed_source_digest_equal",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def identity(data):
    return {"bytes": len(data), "sha256": sha(data)}


def commit(value):
    if not isinstance(value, str) or not re.fullmatch("[0-9a-f]{40}", value):
        raise ValueError("expected a full lower-case Git commit ID")
    return value


@lru_cache(maxsize=None)
def resolve(rev):
    obj = subprocess.check_output(
        ["git", "--no-replace-objects", "cat-file", "-t", commit(rev)], cwd=ROOT)
    if obj != b"commit\n":
        raise ValueError(f"{rev} does not name a commit")
    return rev


def blob(rev, path):
    return subprocess.check_output(
        ["git", "--no-replace-objects", "cat-file", "blob", f"{resolve(rev)}:{path}"],
        cwd=ROOT)


def unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key!r}")
        result[key] = value
    return result


def digest(value):
    if not isinstance(value, str) or not re.fullmatch("[0-9a-f]{64}", value):
        raise ValueError("invalid SHA-256")
    return value


def file_record(row):
    size = row["bytes"]
    if type(size) is not int or size < 0:
        raise ValueError("invalid byte count")
    return {"bytes": size, "sha256": digest(row["sha256"])}


def manifest(metadata, kind):
    if metadata["source_digest_encoding"] != ENCODING[kind]:
        raise ValueError("unexpected source digest encoding")
    rows = metadata["source_files"]
    if not isinstance(rows, list):
        raise ValueError("expected an array of source files")
    count, expected = PATH_PINS[kind]
    paths = tuple(row["path"] for row in rows)
    declared_paths = metadata["source_paths"] if kind == "odd" else paths
    if kind == "odd" and not isinstance(declared_paths, list):
        raise ValueError("expected an array of source paths")
    if (len(paths) != count or len(set(paths)) != count
            or any(not isinstance(p, str) or not p or "\n" in p for p in paths)
            or tuple(declared_paths) != paths or sha("\n".join(paths).encode()) != expected):
        raise ValueError("source path list differs from the ordered audit baseline")
    return {row["path"]: file_record(row) for row in rows}


def frame(data):
    return len(data).to_bytes(8, "big") + data


@lru_cache(maxsize=None)
def measure(rev, paths):
    combined = hashlib.sha256()
    files = {}
    for path in paths:
        data = blob(rev, path)
        data.decode("utf-8")
        combined.update(frame(path.encode("utf-8")))
        combined.update(frame(data))
        files[path] = identity(data)
    return combined.hexdigest(), files


def compare(saved, recorded_digest, tree_digest, files):
    differences = {
        path: {"recorded": row, "git": files[path]}
        for path, row in saved.items() if row != files[path]
    }
    return {
        "git_digest": tree_digest,
        "combined_matches": tree_digest == digest(recorded_digest),
        "file_mismatches": differences,
        "matches": tree_digest == recorded_digest and not differences,
    }


def workflow_pin(text):
    def pin(key):
        values = re.findall(r'(?m)^[ \t]*odd_corpus_' + key + r'="([^"]+)"[ \t]*$', text)
        if len(values) != 1:
            raise ValueError(f"missing or ambiguous workflow pin for {key}")
        return values[0]

    size = pin("bytes")
    if not re.fullmatch("[1-9][0-9]*", size):
        raise ValueError("invalid workflow byte count")
    return {"bytes": int(size), "sha256": digest(pin("sha256"))}


def valid_receipt_claims(receipt):
    checks = receipt["checks"]
    return (receipt["status"] == "producer_source_digest_bound_to_recorded_git_tree"
            and type(receipt["source_files_checked"]) is int
            and receipt["source_files_checked"] == len(receipt["source_files"])
            and isinstance(checks, dict) and set(checks) == BINARY_CHECKS
            and all(value is True for value in checks.values()))


def inspect(rev, kind):
    raw = blob(rev, ODD if kind == "odd" else BINARY)
    catalog = json.loads(raw, object_pairs_hook=unique_keys)
    if catalog["schema_version"] != f"{kind}-subgroup-transfer-certificates/v1":
        raise ValueError(f"unexpected {kind} schema")
    producer = catalog["producer"]
    origin = commit(producer["git_commit"])
    recorded = digest(producer["source_sha256"])
    extra = {}
    if kind == "odd":
        saved = manifest(producer, kind)
        proof, = catalog["proof_artifacts"]
        if proof["path"] != PROOF:
            raise ValueError("unexpected Lean artifact path")
        extra["proof_bytes_match"] = file_record(proof) == identity(blob(origin, PROOF))
        pin = workflow_pin(blob(rev, WORKFLOW).decode())
        extra["workflow_pin"] = pin
        extra["workflow_matches"] = pin == identity(raw)
    else:
        receipt = json.loads(blob(rev, RECEIPT), object_pairs_hook=unique_keys)
        if receipt["schema_version"] != "binary-subgroup-transfer-source-verification/v1":
            raise ValueError("unexpected binary source receipt schema")
        saved = manifest(receipt, kind)
        extra["receipt_matches"] = (
            commit(receipt["producer_commit"]) == origin
            and valid_receipt_claims(receipt)
            and digest(receipt["source_sha256"]) == recorded
            and receipt["corpus"]["schema_version"] == catalog["schema_version"]
            and file_record(receipt["corpus"]) == identity(raw)
            and receipt["verifier"]["path"] == VERIFIER
            and digest(receipt["verifier"]["sha256"]) == sha(blob(rev, VERIFIER))
        )
    paths = tuple(saved)
    original = compare(saved, recorded, *measure(origin, paths))
    if kind == "binary":
        extra["receipt_matches"] &= original["matches"]
    snapshot = compare(saved, recorded, *measure(rev, paths))
    summary = catalog["summary"]
    del catalog["producer"]
    payload = json.dumps(catalog, sort_keys=True, ensure_ascii=False, allow_nan=False,
                         separators=(",", ":")).encode()
    return {
        "catalog": identity(raw),
        "payload_without_producer_sha256": sha(payload),
        "maps": summary[f"{kind}_maps"],
        "named_records": summary["named_subgroup_records"],
        "marked_supported": summary["supported_named_subgroup_records"],
        "producer": origin, "source_count": len(paths), "recorded_digest": recorded,
        "at_producer": original, "at_snapshot": snapshot, **extra,
    }, paths


def snapshot(rev):
    odd, odd_paths = inspect(rev, "odd")
    binary, binary_paths = inspect(rev, "binary")
    paths = set(odd_paths + binary_paths)
    paths.update([ODD, BINARY, VERIFIER, "scripts/test_verify_binary_transfer_source.mjs",
                  WORKFLOW, PROOF, RECEIPT])
    return {"revision": rev, "odd": odd, "binary": binary}, tuple(sorted(paths))


def differences(left, right, paths):
    # Compare Git blob IDs directly. A missing revision or path is an input error.
    def ids(rev):
        values = subprocess.check_output(
            ["git", "--no-replace-objects", "rev-parse",
             *(f"{resolve(rev)}:{path}" for path in paths)], cwd=ROOT).splitlines()
        if len(values) != len(paths):
            raise ValueError("missing blob IDs")
        return values

    return [p for p, x, y in zip(paths, ids(left), ids(right)) if x != y]


def history():
    snapshots = {}
    for label, rev in SNAPSHOTS.items():
        snapshots[label], paths = snapshot(rev)
    return {
        "snapshots": snapshots,
        "pr8526": {
            "base": CENSUS_BASE, "head": CENSUS_HEAD, "distinct_inputs": len(paths),
            "changed_paths": differences(CENSUS_BASE, CENSUS_HEAD, paths),
            "subsequent_changes_on_main": differences(CENSUS_BASE, SNAPSHOTS["dec17_main"], paths),
        },
    }


def matches(row):
    odd, binary = row["odd"], row["binary"]
    return (odd["workflow_matches"] and odd["proof_bytes_match"] and binary["receipt_matches"]
            and all(row[k][t]["matches"] for k in ("odd", "binary")
                    for t in ("at_producer", "at_snapshot")))


def render(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--revision", help="audit one full Git commit using these pinned manifests")
    mode.add_argument("--check", action="store_true", help="compare the historical report byte for byte")
    args = cli.parse_args()
    try:
        if args.revision is not None:
            row, _ = snapshot(args.revision)
            sys.stdout.buffer.write(render(row))
            return 0 if matches(row) else 1
        data = render(history())
        if args.check:
            if data != REPORT.read_bytes():
                print("historical report differs", file=sys.stderr)
                return 1
            print("Historical report reproduced, including the recorded mismatches.")
        else:
            sys.stdout.buffer.write(data)
        return 0
    except (KeyError, OSError, TypeError, ValueError, subprocess.CalledProcessError) as error:
        print(f"cannot evaluate catalog inputs: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
