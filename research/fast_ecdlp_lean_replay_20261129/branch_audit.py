#!/usr/bin/env python3
"""Bind the m=5 small-input branch calculation to pinned Lean source."""

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

PINNED_REVISION = "d1deb5abe008e981206ed58cbd83012b6afc3740"


def source(root, relative, required):
    data = (root / relative).read_bytes()
    text = data.decode()
    for literal in required:
        assert literal in text, (relative, literal)
    return text, hashlib.sha256(data).hexdigest()


def ceil_root(n, degree):
    low, high = 0, 1 << ((n.bit_length() + degree - 1) // degree)
    while low + 1 < high:
        middle = (low + high) // 2
        if middle**degree >= n:
            high = middle
        else:
            low = middle
    return high


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: branch_audit.py pinned-source-dir b677-fixture.json")
    root = Path(sys.argv[1])
    fixture_path = Path(sys.argv[2])
    revision = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
    assert revision == PINNED_REVISION
    reads = {
        "lean/ECDLP/L104_Final.lean": ["theorem subexp_ge2 (r : ℕ)", "SubexponentialRateStmt (r + 1)", "engFullH r"],
        "lean/ECDLP/L65_Fam.lean": ["def Uc (r : ℕ) : ℕ := 1544832 * (r + 1)"],
        "lean/ECDLP/L92_Count.lean": ["def T0of (r : ℕ) : ℕ := 18 * (r + 1) ^ 2 + 3 * (r + 1) + 1"],
        "lean/ECDLP/L92_Hr3.lean": ["def T1 (r : ℕ) : ℕ := max (T0of r) (4 * Uc r ^ 4)", "def engFullH (r : ℕ)", "engBr r (T1 r)"],
        "lean/ECDLP/L92_Br.lean": [".ifLt 0 22 (lookCmd (r + 1) T) eng"],
        "lean/ECDLP/L92_LookOk.lean": ["def lookCmd (m T0 : ℕ) : Cmd := dispatch (fun ℓ => dtree (probesL ℓ) (tabAns m ℓ)) T0"],
        "lean/ECDLP/L92_Look.lean": ["noncomputable def tabAns", "if 0 < Zc m", "seg 0 ℓ ++", "length_probesL", "7 * ℓ"],
        "lean/ECDLP/L65_Rate.lean": ["def len (i : EdgeInp) : ℕ :=", "Nat.size i.p + Nat.size i.a + Nat.size i.b + Nat.size i.xR + Nat.size i.yR + i.π.length + 1", "i.π.length ≤ (r + 1) * (ell i.p r + 1)"],
        "lean/ECDLP/L51_Net.lean": ["def Bd (p n : ℕ) : ℕ := sInf {B | p ≤ B ^ (n + 1)}", "def ell (p n : ℕ) : ℕ := Nat.size (Bd p n)"],
    }
    hashes = {}
    texts = {}
    for relative, required in reads.items():
        texts[relative], hashes[relative] = source(root, relative, required)
    uc_match = re.search(r"def Uc \(r : ℕ\) : ℕ := (\d+) \* \(r \+ 1\)", texts["lean/ECDLP/L65_Fam.lean"])
    assert uc_match
    uc_coefficient = int(uc_match.group(1))
    m, r = 5, 4
    assert m == r + 1
    uc = uc_coefficient * (r + 1)
    t0 = 18 * (r + 1) ** 2 + 3 * (r + 1) + 1
    t1 = max(t0, 4 * uc**4)
    fixture_bytes = fixture_path.read_bytes()
    fixture = json.loads(fixture_bytes)
    p, a, b = (fixture[k] for k in ("p", "a", "b"))
    x_target, y_target = fixture["target"]
    assert (p, a, b) == (2147483647, 847514846, 2087444724)
    bound = ceil_root(p, m)
    ell = bound.bit_length()
    max_prefix = m * (ell + 1)
    fixed_sizes = [n.bit_length() for n in (p, a, b, x_target, y_target)]
    target_input_len = sum(fixed_sizes) + 1
    target_max_prefix_len = target_input_len + max_prefix
    any_r_max_len = sum(n.bit_length() for n in (p, a, b)) + 2 * p.bit_length() + max_prefix + 1
    assert any_r_max_len < t1
    max_256bit_prime = (1 << 256) - 1
    max_256bit_ell = ceil_root(max_256bit_prime, m).bit_length()
    max_256bit_input_len = 5 * 256 + m * (max_256bit_ell + 1) + 1
    assert max_256bit_input_len < t1
    result = {
        "schema": "fast-ecdlp/m5-branch-audit-v1",
        "source_revision": revision,
        "source_file_sha256": hashes,
        "fixture_sha256": hashlib.sha256(fixture_bytes).hexdigest(),
        "m": m,
        "r": r,
        "uc": uc,
        "t0": t0,
        "t1": t1,
        "factor_base_bound": bound,
        "ell": ell,
        "max_prefix_bits": max_prefix,
        "target_no_prefix_len": target_input_len,
        "target_max_prefix_len": target_max_prefix_len,
        "any_curve_point_max_len": any_r_max_len,
        "any_256bit_curve_input_max_len": max_256bit_input_len,
        "target_no_prefix_lookup_probes": 7 * target_input_len,
        "branch_for_all_b677_queries": "lookCmd (lookup decision tree)",
        "lookup_leaf_definition": "noncomputable tabAns tests 0 < Zc m",
    }
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
