#!/usr/bin/env python3
"""Frozen paired E40 m=5 coordinate-search panel; never retries a case.

Usage: run_search_panel.py SOLVER BASELINE NEW_OUTPUT_DIR

The solver receives an ID derived only from public coordinates, not the
fixture's planted/absent label. This runner checks toy verdicts and every
returned point, retains incomplete processes as censors, and keeps the
2+3 comparator's setup/first/full costs distinct. It supplies no full-F4
field-operation calibration or ECDLP result.
"""

import hashlib
import itertools
import json
import os
import platform
import resource
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
AS_LIMIT = 2 * 1024**3
CASES = (
    ("p8191_b8_pos", 8191, 8, 7706, 1806, "relation", 5, 80, 40),
    ("p8191_b8_miss", 8191, 8, 0, 2791, "miss", 5, 80, 40),
    ("p8191_b16_pos", 8191, 16, 1283, 3333, "relation", 9, 672, 144),
    ("p8191_b16_miss", 8191, 16, 1, 1857, "miss", 9, 672, 144),
    ("p131071_b16_pos", 131071, 16, 79498, 55590, "relation", 8, 448, 112),
    ("p131071_b16_miss", 131071, 16, 0, 81538, "miss", 8, 448, 112),
    ("p131071_b32_pos", 131071, 32, 48707, 113968, "relation", 11, 1320, 220),
    ("p131071_b32_miss", 131071, 32, 0, 81538, "miss", 11, 1320, 220),
)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def public_id(p, b, r, s):
    payload = f"m5-input/v1|{p}|{b}|{r}|{s}".encode("ascii")
    return "q" + hashlib.sha256(payload).hexdigest()[:16]


def source_custody():
    fixed = [
        "research/m61_dickson_m5_20261204/PROTOCOL.md",
        "research/m61_dickson_m5_20261204/run_search_panel.py",
        "research/m61_dickson_m5_20261204/baseline/baseline.rs",
        "research/m61_dickson_m5_20261204/control/producer.rs",
        "research/m61_dickson_m5_20261204/control/verifier.rs",
    ]
    solver_dir = "research/m61_dickson_m5_20261204/solver"
    tracked = subprocess.run(
        ["git", "ls-files", "--", solver_dir], cwd=REPO,
        capture_output=True, text=True, check=True,
    ).stdout.splitlines()
    if not tracked or not any(path.endswith(".rs") for path in tracked):
        raise ValueError("no committed Rust coordinate solver source")
    paths = fixed + tracked
    subprocess.run(
        ["git", "ls-files", "--error-unmatch", "--", *paths], cwd=REPO,
        capture_output=True, text=True, check=True,
    )
    dirty = subprocess.run(
        ["git", "status", "--porcelain", "--untracked-files=all", "--", *fixed,
         solver_dir, "research/m61_dickson_m5_20261204/baseline"],
        cwd=REPO, capture_output=True, text=True, check=True,
    ).stdout.strip()
    if dirty:
        raise ValueError(f"search source not frozen: {dirty}")
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=REPO,
        capture_output=True, text=True, check=True,
    ).stdout.strip()
    return head, {path: digest(REPO / path) for path in paths}


def external_call(command, prefix, deadline):
    """One fresh child, a hard address-space and wall cap, wait4 receipt."""
    stdout = Path(str(prefix) + ".stdout")
    stderr = Path(str(prefix) + ".stderr")
    start = time.monotonic_ns()
    usage = None
    timed_out = False
    error = None
    returncode = None
    child_env = os.environ.copy()
    child_env.update(RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1",
                     OPENBLAS_NUM_THREADS="1", RUST_TEST_THREADS="1")

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (AS_LIMIT, AS_LIMIT))

    with stdout.open("wb") as out, stderr.open("wb") as err:
        try:
            child = subprocess.Popen(command, stdout=out, stderr=err,
                                     start_new_session=True, env=child_env,
                                     preexec_fn=limit)
            while True:
                pid, status, usage = os.wait4(child.pid, os.WNOHANG)
                if pid:
                    returncode = os.waitstatus_to_exitcode(status)
                    break
                if time.monotonic_ns() - start >= deadline * 1_000_000_000:
                    timed_out = True
                    try:
                        os.killpg(child.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    _, status, usage = os.wait4(child.pid, 0)
                    returncode = os.waitstatus_to_exitcode(status)
                    break
                time.sleep(0.02)
        except (OSError, subprocess.SubprocessError) as exc:
            error = f"{type(exc).__name__}: {exc}"
            err.write(error.encode())
    record = {
        "schema": "m5-search-external-call/v1", "command": command,
        "deadline_seconds": deadline, "rlimit_as_bytes": AS_LIMIT,
        "thread_env": {key: child_env[key] for key in
                       ("RAYON_NUM_THREADS", "OMP_NUM_THREADS",
                        "OPENBLAS_NUM_THREADS", "RUST_TEST_THREADS")},
        "wall_ns": time.monotonic_ns() - start, "timed_out": timed_out,
        "returncode": returncode, "error": error,
        "user_cpu_ns": round(usage.ru_utime * 1e9) if usage else None,
        "system_cpu_ns": round(usage.ru_stime * 1e9) if usage else None,
        "peak_rss_kib": usage.ru_maxrss if usage else None,
        "stdout_sha256": digest(stdout), "stderr_sha256": digest(stderr),
    }
    write_json(Path(str(prefix) + ".call.json"), record)
    return record


def rhs(x, p):
    return (x*x*x - 3*x + 40) % p


def dickson(x, b, p):
    value = x
    for _ in range(b.bit_length() - 1):
        value = (value*value - 2) % p
    return value


def jac_add(a, b, p):
    """Independent Jacobian arithmetic for returned-point replay."""
    if a is None:
        return b
    if b is None:
        return a
    x1, y1, z1 = a
    x2, y2, z2 = b
    z1sq, z2sq = z1*z1 % p, z2*z2 % p
    u1, u2 = x1*z2sq % p, x2*z1sq % p
    s1, s2 = y1*z2sq*z2 % p, y2*z1sq*z1 % p
    if u1 == u2:
        if s1 != s2 or y1 == 0:
            return None
        yy = y1*y1 % p
        m = (3*x1*x1 - 3*z1sq*z1sq) % p
        t = 4*x1*yy % p
        xx = (m*m - 2*t) % p
        return xx, (m*(t-xx) - 8*yy*yy) % p, 2*y1*z1 % p
    h = (u2-u1) % p
    d = (s2-s1) % p
    h2 = h*h % p
    h3 = h2*h % p
    xx = (d*d - h3 - 2*u1*h2) % p
    yy = (d*(u1*h2-xx) - s1*h3) % p
    return xx, yy, h*z1*z2 % p


def to_affine(point, p):
    if point is None:
        return None
    x, y, z = point
    zi = pow(z, p-2, p)
    return x*zi*zi % p, y*zi*zi*zi % p


def require_points(raw, p, b, target):
    if not isinstance(raw, list) or len(raw) != 5:
        raise ValueError("witness must contain five points")
    points = []
    acc = None
    for pair in raw:
        if not isinstance(pair, list) or len(pair) != 2 or any(type(x) is not int for x in pair):
            raise ValueError("witness point shape")
        x, y = pair
        if not (0 <= x < p and 0 <= y < p):
            raise ValueError("noncanonical witness point")
        if y*y % p != rhs(x, p) or dickson(x, b, p) != 0:
            raise ValueError("witness point not on curve/base")
        points.append((x, y))
        acc = jac_add(acc, (x, y, 1), p)
    if len({x for x, _ in points}) != 5:
        raise ValueError("witness repeats an x column")
    if to_affine(acc, p) != target:
        raise ValueError("witness point sum mismatch")
    return points


def poly_mul(a, b, p):
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i+j] = (out[i+j] + ai*bj) % p
    return out


def poly_mod(a, q, p):
    a = a[:]
    while len(a) >= len(q):
        lead = a.pop()
        if lead:
            offset = len(a) - len(q) + 1
            for j in range(len(q) - 1):
                a[offset+j] = (a[offset+j] - lead*q[j]) % p
    return a


def require_section(witness, points, p, b, target):
    values = witness.get("values")
    d = witness.get("d")
    q = witness.get("q")
    if (not isinstance(values, list) or len(values) != 4
            or any(type(v) is not int or not 0 <= v < p for v in values)
            or type(d) is not int or not 0 <= d < p
            or not isinstance(q, list) or len(q) != 6
            or any(type(v) is not int or not 0 <= v < p for v in q)
            or q[-1] != 1):
        raise ValueError("section parameter/quintic shape")
    bb, cc, u, v = values
    r, s = target
    expected_d = (s*(u*r+v) - r**3 - bb*r*r - cc*r) % p
    if d != expected_d:
        raise ValueError("section target normalization mismatch")
    a = [d, cc, bb, 1]
    ycoef = [v, u]
    f = [40, p-3, 0, 1]
    aa = poly_mul(a, a, p)
    fb2 = poly_mul(f, poly_mul(ycoef, ycoef, p), p)
    w = [(x-y) % p for x, y in itertools.zip_longest(aa, fb2, fillvalue=0)]
    if w != poly_mul([(-r) % p, 1], q, p):
        raise ValueError("section resultant quintic mismatch")
    from_roots = [1]
    for x, y in points:
        if (x**3 + bb*x*x + cc*x + d + (u*x+v)*y) % p:
            raise ValueError("witness does not lie on supplied section")
        if (u*x+v) % p == 0:
            raise ValueError("section recovery denominator vanishes")
        from_roots = poly_mul(from_roots, [(-x) % p, 1], p)
    if q != from_roots:
        raise ValueError("quintic does not have witness roots")
    rem = [0, 1]
    for _ in range(b.bit_length() - 1):
        rem = poly_mod(poly_mul(rem, rem, p), q, p)
        rem[0] = (rem[0] - 2) % p
    if any(rem):
        raise ValueError("Dickson quotient remainder nonzero")


def validate_baseline(data, fixture):
    _, p, b, r, s, expected, length, triples, pairs = fixture
    if (not isinstance(data, dict) or data.get("schema") != "m5-2plus3/v1"
            or data.get("p") != p or data.get("B") != b
            or data.get("target") != [r, s] or data.get("L") != length
            or data.get("dickson_roots") != b
            or data.get("triple_entries") != triples
            or data.get("pair_probes_full") != pairs):
        raise ValueError("baseline input/setup census mismatch")
    expected_count = 1 if expected == "relation" else 0
    if data.get("unique_witnesses") != expected_count:
        raise ValueError("baseline exact toy truth mismatch")
    if data.get("verdict") != ("solutions" if expected_count else "miss"):
        raise ValueError("baseline verdict mismatch")
    first = data.get("first_witness")
    if expected_count:
        require_points(first, p, b, (r, s))
    elif first is not None:
        raise ValueError("baseline miss contains witness")
    if data.get("pair_probes_first") not in range(1, pairs+1):
        raise ValueError("baseline first-probe count")
    if expected_count == 0 and data["pair_probes_first"] != pairs:
        raise ValueError("baseline miss did not scan all pairs")
    for key in ("root_setup_ops", "triple_setup_ops", "query_first_ops", "query_full_ops"):
        ops = data.get(key)
        if not isinstance(ops, dict) or any(type(ops.get(n)) is not int or ops[n] < 0
                                            for n in ("adds", "muls", "invs", "group_calls")):
            raise ValueError(f"baseline {key} missing phase counts")


def validate_solver(data, qid, fixture):
    _, p, b, r, s, expected, _, _, _ = fixture
    if (not isinstance(data, dict) or data.get("schema") != "m5-coordinate-solver/v1"
            or data.get("id") != qid or data.get("p") != p or data.get("B") != b
            or data.get("target") != [r, s]):
        raise ValueError("solver public-input receipt mismatch")
    status = data.get("status")
    complete = data.get("complete")
    if status not in ("relation", "miss", "undetermined") or type(complete) is not bool:
        raise ValueError("solver status/completeness shape")
    witnesses = data.get("witnesses")
    if not isinstance(witnesses, list):
        raise ValueError("solver witness list shape")
    valid = 0
    for witness in witnesses:
        if not isinstance(witness, dict) or type(witness.get("valid")) is not bool:
            raise ValueError("solver witness object shape")
        if witness["valid"]:
            points = require_points(witness.get("points"), p, b, (r, s))
            require_section(witness, points, p, b, (r, s))
            valid += 1
    if not complete or status == "undetermined":
        return "censored", data.get("censor_reason") or "solver_incomplete"
    if data.get("censor_reason") not in (None, ""):
        raise ValueError("complete solver reports censor reason")
    if (status != expected or (status == "relation" and valid == 0)
            or (status == "miss" and valid != 0)):
        raise ValueError("solver verdict conflicts with exact toy truth/witness")
    return "complete", None


def load_one_json(path):
    content = Path(path).read_text()
    lines = content.splitlines()
    if len(lines) != 1:
        raise ValueError("expected exactly one JSON output line")
    return json.loads(lines[0])


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: run_search_panel.py SOLVER BASELINE NEW_OUTPUT_DIR")
    solver, baseline, output = map(Path, sys.argv[1:])
    solver, baseline, output = solver.resolve(), baseline.resolve(), output.resolve()
    if output.exists():
        raise ValueError("output directory must not exist")
    if not solver.is_file() or not baseline.is_file():
        raise ValueError("solver/baseline binary missing")
    head, sources = source_custody()
    output.mkdir(parents=True)
    cases_out = []
    for index, fixture in enumerate(CASES):
        label, p, b, r, s, expected, _, _, _ = fixture
        qid = public_id(p, b, r, s)
        deadline = 180 if b == 32 else 120
        internal_budget = deadline - 2
        candidate_dir = output / "candidate" / qid
        reference_dir = output / "baseline" / qid
        candidate_dir.mkdir(parents=True)
        reference_dir.mkdir(parents=True)
        solver_file = candidate_dir / "solver.json"
        solver_cmd = [str(solver), qid, str(p), str(b), str(r), str(s),
                      str(internal_budget), str(solver_file)]
        baseline_cmd = [str(baseline), str(p), str(b), str(r), str(s)]
        launch_order = ("candidate", "baseline") if index % 2 == 0 else ("baseline", "candidate")
        calls = {}
        for arm in launch_order:
            if arm == "candidate":
                calls[arm] = external_call(solver_cmd, candidate_dir / "process", deadline)
            else:
                calls[arm] = external_call(baseline_cmd, reference_dir / "process", deadline)
        baseline_ok = False
        baseline_reason = None
        try:
            if calls["baseline"]["returncode"] != 0 or calls["baseline"]["timed_out"]:
                raise ValueError("baseline process incomplete")
            data = load_one_json(reference_dir / "process.stdout")
            validate_baseline(data, fixture)
            baseline_ok = True
        except (OSError, UnicodeError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
            baseline_reason = f"{type(exc).__name__}: {exc}"
        candidate_state = "censored"
        candidate_reason = None
        if calls["candidate"]["returncode"] != 0 or calls["candidate"]["timed_out"]:
            candidate_reason = "candidate_process_failure"
        elif not solver_file.is_file():
            candidate_reason = "candidate_receipt_missing"
        else:
            try:
                data = json.loads(solver_file.read_text())
                candidate_state, candidate_reason = validate_solver(data, qid, fixture)
            except (OSError, UnicodeError, ValueError, KeyError, TypeError, json.JSONDecodeError) as exc:
                candidate_reason = f"independent_replay_failure: {type(exc).__name__}: {exc}"
        row = {
            "fixture_id": label, "public_input_id": qid,
            "p": p, "B": b, "target": [r, s], "expected_truth": expected,
            "wall_cap_seconds": deadline, "solver_budget_seconds": internal_budget,
            "launch_order": launch_order, "baseline_call": calls["baseline"],
            "baseline_stdout_sha256": digest(reference_dir / "process.stdout"),
            "baseline_verified": baseline_ok, "baseline_reason": baseline_reason,
            "candidate_call": calls["candidate"],
            "candidate_receipt_path": str(solver_file.relative_to(output)) if solver_file.is_file() else None,
            "candidate_receipt_sha256": digest(solver_file) if solver_file.is_file() else None,
            "candidate_state": candidate_state, "candidate_reason": candidate_reason,
        }
        cases_out.append(row)
        write_json(output / "checkpoint.json", {"schema": "m5-search-checkpoint/v1", "cases": cases_out})
        print(f"{label}: baseline={'ok' if baseline_ok else 'failed'} candidate={candidate_state}", flush=True)
    baseline_all = all(row["baseline_verified"] for row in cases_out)
    censors = sum(row["candidate_state"] != "complete" for row in cases_out)
    replay_rejections = sum(
        str(row["candidate_reason"]).startswith("independent_replay_failure")
        for row in cases_out
    )
    status = ("invalid_baseline" if not baseline_all else
              "candidate_replay_rejected" if replay_rejections else
              "verified" if censors == 0 else "verified_with_censors")
    summary = {
        "schema": "m5-search-paired-panel/v1", "source_head": head,
        "source_sha256": sources, "candidate_sha256": digest(solver),
        "baseline_sha256": digest(baseline), "platform": platform.platform(),
        "python": sys.version.split()[0], "logical_cpus": os.cpu_count(),
        "rlimit_as_bytes": AS_LIMIT, "cases": cases_out,
        "complete_coordinate_cases": len(cases_out) - censors,
        "censored_coordinate_cases": censors,
        "candidate_replay_rejections": replay_rejections, "status": status,
        "cost_limit": "Candidate F4 row-reduction field_ops are partial. Full solver field work, rank, descent and matched rho remain unpriced unless separately measured.",
    }
    write_json(output / "panel_summary.json", summary)
    print(status, len(cases_out), "paired cases", censors, "candidate censors", flush=True)
    return 0 if baseline_all and replay_rejections == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
