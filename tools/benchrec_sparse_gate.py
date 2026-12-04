#!/usr/bin/env python3
"""Local sparse-checkout pre-push gate for benchmark records.

The shared benchrec.py checker remains the authority in a full checkout and
CI. In a sparse checkout, old records can name archived data and reports that
are not present locally, and main already contains historical record debt.
This gate defers only records unchanged from the merge base. It fully checks
new/edited records, changed evidence paths, new benchmark entries, the local
open list, and the generated progress report. It never claims S3 verification.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import benchrec


def git_paths(root: Path, *args: str) -> set[str]:
    return set(filter(None, benchrec.git(root, *args).split("\0")))


def base_blobs(root: Path, base: str, directory: str) -> dict[str, str]:
    out = {}
    for item in benchrec.git(root, "ls-tree", "-r", "-z", base, "--", directory).split("\0"):
        if not item or "\t" not in item:
            continue
        meta, path = item.split("\t", 1)
        fields = meta.split()
        if len(fields) == 3 and fields[1] == "blob":
            out[path] = fields[2]
    return out


def git_blob_oid(path: Path, object_format: str) -> str:
    data = path.read_bytes()
    digest = hashlib.new(object_format)
    digest.update(f"blob {len(data)}\0".encode())
    digest.update(data)
    return digest.hexdigest()


def base_blob_oid(root: Path, base: str, path: str) -> str | None:
    if not path or Path(path).is_absolute() or ".." in Path(path).parts:
        return None
    rows = base_blobs(root, base, path)
    return rows.get(path)


def referenced_paths(rec: dict) -> list[tuple[str, str, dict | None]]:
    out = []
    raw_items = rec.get("raw") if isinstance(rec.get("raw"), list) else []
    for raw in raw_items:
        if isinstance(raw, dict) and isinstance(raw.get("path"), str):
            out.append(("raw", raw["path"], raw))
    reports = rec.get("reports", {})
    if isinstance(reports, dict):
        for key in ("pdf", "svg", "png"):
            value = reports.get(key)
            paths = value if isinstance(value, list) else [value]
            for path in paths:
                if isinstance(path, str) and path:
                    out.append(("report", path, None))
    if isinstance(rec.get("validation"), str) and rec["validation"]:
        out.append(("validation", rec["validation"], None))
    entries = rec.get("entries") if isinstance(rec.get("entries"), list) else []
    for path in entries:
        if isinstance(path, str):
            out.append(("entry", path, None))
    return out


def affected(path: str, changed: set[str], manifests_changed: set[str], *, directory=False) -> bool:
    if path in changed:
        return True
    prefix = path.rstrip("/") + "/"
    if directory and any(p.startswith(prefix) for p in changed):
        return True
    for manifest in manifests_changed:
        parent = Path(manifest).parent.as_posix()
        if parent == "." or path.startswith(parent.rstrip("/") + "/"):
            return True
    return False


def check_historical_evidence(root: Path, recs: list[tuple[str, dict]],
                              old_records: set[str], changed: set[str],
                              manifests: dict[str, str], base: str,
                              object_format: str) -> tuple[list[str], int]:
    problems = []
    checked = 0
    manifests_changed = {p for p in changed if Path(p).name == ".artifacts.json"}
    for name, rec in recs:
        if name not in old_records or not isinstance(rec, dict):
            continue
        for kind, path, raw in referenced_paths(rec):
            is_changed = affected(path, changed, manifests_changed, directory=(kind == "entry"))
            local = root / path
            if not is_changed and not (kind == "raw" and local.is_file()):
                continue
            checked += 1
            if kind == "raw":
                assert raw is not None
                digest = raw.get("sha256")
                size = raw.get("bytes")
                metadata_bad = (not isinstance(digest, str)
                                or not re.fullmatch(r"[0-9a-f]{64}", digest)
                                or type(size) is not int or size < 0
                                or not str(raw.get("s3_uri", "")).startswith("s3://"))
                if is_changed and metadata_bad:
                    problems.append(f"{name}: changed raw {path} has invalid metadata")
                elif local.is_file() and not metadata_bad:
                    if benchrec.sha256_file(local) != digest or local.stat().st_size != size:
                        inherited = (not is_changed and (oid := base_blob_oid(root, base, path))
                                     and git_blob_oid(local, object_format) == oid)
                        if not inherited:
                            problems.append(f"{name}: raw {path} differs from its recorded sha256 or bytes")
                elif is_changed and manifests.get(path) != digest:
                    # A prior `uploaded` flag does not verify a branch-changed
                    # missing path locally. Full CI remains the S3 authority.
                    problems.append(f"{name}: changed raw {path} is missing or unarchived")
            elif kind == "entry":
                if not local.is_dir():
                    problems.append(f"{name}: changed entry directory {path} is missing")
            elif not local.is_file() and path not in manifests:
                problems.append(f"{name}: changed {kind} {path} is missing")
    return problems, checked


def sparse_gate(root: Path, cfg: dict, base_ref: str) -> int:
    if benchrec.git(root, "config", "--bool", "core.sparseCheckout", check=False).strip() != "true":
        print("benchrec sparse gate: full checkout; running shared benchrec.py gate")
        return benchrec.cmd_gate(argparse.Namespace(), root, cfg)

    base = benchrec.git(root, "merge-base", "HEAD", base_ref, check=False).strip()
    if not re.fullmatch(r"[0-9a-f]{40}", base):
        print(f"FAIL: no valid merge base for {base_ref}; cannot defer historical records")
        return 1
    records_dir = cfg["records_dir"].rstrip("/")
    old_blob_map = {path: oid for path, oid in base_blobs(root, base, records_dir).items()
                    if path.endswith(".json")
                    and len(Path(path).parts) == len(Path(records_dir).parts) + 1}
    old_paths = set(old_blob_map)
    changed = git_paths(root, "diff", "--no-ext-diff", "--name-only", "-z",
                        "--no-renames", base, "--")
    changed |= git_paths(root, "ls-files", "--others", "--exclude-standard", "-z")
    recs = benchrec.all_records(root, cfg)
    present_records = {name for name, _ in recs}
    object_format = benchrec.git(root, "rev-parse", "--show-object-format=storage").strip()
    if object_format not in ("sha1", "sha256"):
        print(f"FAIL: unsupported Git object format {object_format!r}")
        return 1
    old_records = {
        name for name, _ in recs if name in old_paths and name not in changed
        and git_blob_oid(root / name, object_format) == old_blob_map[name]
    }
    manifests = benchrec.artifact_manifests(root)
    problems = []
    for name in sorted(old_paths - present_records):
        problems.append(f"{name}: base record is absent from sparse checkout; hydrate records metadata")
    fresh = 0
    for name, rec in recs:
        if name in old_records:
            continue
        fresh += 1
        try:
            problems.extend(benchrec.record_errors(root, cfg, rec, name,
                                                   require_closed=True, manifests=manifests))
        except (TypeError, KeyError, AttributeError, ValueError) as exc:
            problems.append(f"{name}: malformed new/edited record: {exc}")
        if name in old_paths:
            old = benchrec.committed_record(root, base, name)
            if old is None:
                problems.append(f"{name}: cannot read base record")
            else:
                try:
                    status = json.loads(old).get("status")
                except (ValueError, AttributeError):
                    problems.append(f"{name}: base record metadata is unreadable")
                else:
                    if status in ("measured", "invalid", "censored"):
                        problems.append(f"{name}: closed historical record is immutable")
    old_problems, evidence_checked = check_historical_evidence(
        root, recs, old_records, changed, manifests, base, object_format)
    problems.extend(old_problems)
    changed_entries = benchrec.new_entries(root, cfg, list(changed))
    fresh_entries = {d for name, rec in recs if name not in old_records
                     for d in (rec.get("entries") if isinstance(rec.get("entries"), list) else [])
                     if isinstance(d, str)}
    historical_entries = {d for name, rec in recs if name in old_records
                          for d in (rec.get("entries") if isinstance(rec.get("entries"), list) else [])
                          if isinstance(d, str)}
    new_entries = set()
    for entry in sorted(changed_entries):
        if base_blobs(root, base, entry):
            if entry not in historical_entries:
                problems.append(f"{entry}: changed historical benchmark entry has no unchanged bench.record/v1")
        else:
            new_entries.add(entry)
            if entry not in fresh_entries:
                problems.append(f"{entry}: new benchmark entry has no new/edited bench.record/v1")
        if not (root / entry).is_dir():
            problems.append(f"{entry}: changed benchmark entry directory is missing")
    for item in benchrec.open_list(root):
        problems.append(f"{item['record']}: opened {item['opened']} and not closed")
    try:
        stale = benchrec.progress_stale(root, cfg)
    except (ValueError, KeyError, TypeError) as exc:
        problems.append(f"progress report cannot be checked: {exc}")
    else:
        if stale:
            problems.append("progress report is stale: " + ", ".join(stale))
    for problem in problems:
        print("FAIL: " + problem)
    print(f"benchrec sparse gate: {len(old_records)} unchanged historical record(s) deferred; "
          f"{fresh} new/edited record(s), {evidence_checked} changed historical evidence "
          f"path(s), {len(new_entries)} new benchmark entry/entries checked")
    if problems:
        print(f"benchrec sparse gate: {len(problems)} problem(s); full CI check remains unchanged")
        return 1
    print("benchrec sparse gate: OK (local only; S3 not verified)")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default="origin/main")
    args = parser.parse_args()
    root = benchrec.repo_root()
    return sparse_gate(root, benchrec.load_config(root), args.base)


if __name__ == "__main__":
    sys.exit(main())
