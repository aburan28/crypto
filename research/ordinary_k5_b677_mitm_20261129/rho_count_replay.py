#!/usr/bin/env python3
"""Post-hoc source-bound group-addition accounting for the B677 rho diagnostic.

No rho walk is rerun. The published walk count and fixed SplitMix stream
determine the scalar calls whose internal additions the diagnostic omitted.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
DIAG = ROOT / "research/prime31_graph_ecdlp_20261123/evidence/beat-rho-diagnostic-20261128"
INPUTS = {
    DIAG / "rho_neg_dp.rs": "2b0e87dfee5e3257ff9fb5b3d05dd8d4d73bf797b7981826477a0b80763bc587",
    DIAG / "paired7-current.jsonl": "48d3615c85b2fb42aa5c3b9c910d4551fc744a73c24c4fc5db7a76635932f804",
    DIAG / "README.md": "1817aebf805be9abaef1ea931c4e5648de8e8f959e95b4bb44ec281312fe88e9",
    ROOT / "research/prime31_ic_20261115/native/lib.rs": "52b30e41478b0306603db7d09bcb17377cae64efcfd78d4c34db7bf91325a867",
}
MASK = (1 << 64) - 1
ORDER = 2_147_446_831
JUMPS = 64
SEED = 0x575A46524F4E5431
REPORTED_LOCAL_ADDS = 45_177


def word(state: int) -> tuple[int, int]:
    state = (state + 0x9E3779B97F4A7C15) & MASK
    value = state
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK
    return state, value ^ (value >> 31)


def scalar_additions(k: int) -> int:
    # Arithmetic::scalar calls add once per set bit and once per scanned bit.
    return k.bit_count() + k.bit_length()


def main() -> None:
    for path, expected in INPUTS.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, path
    source = (DIAG / "rho_neg_dp.rs").read_text()
    arithmetic = (ROOT / "research/prime31_ic_20261115/native/lib.rs").read_text()
    assert "const R: usize = 64;" in source
    assert "let mut rng=0x575a_4652_4f4e_5431u64;" in source
    assert "setup_adds+=1;" in source and "let mut adds=setup_adds;" in source
    assert "if ar.scalar(PRIME31,d,g)==Q" in source
    assert "if k & 1 != 0 {" in arithmetic and "q = self.add(e, q, q);" in arithmetic
    assert "45,177 counted additions" in (DIAG / "README.md").read_text()

    paired = [json.loads(line) for line in (DIAG / "paired7-current.jsonl").read_text().splitlines()]
    rho = [record for record in paired if record["arm"] == "rho"]
    assert len(rho) == 7
    assert {(record["walks"], record["steps"], record["scalar"]) for record in rho} == {
        (355, 44_428, 987_654_321)
    }
    walks, _, d = rho[0]["walks"], rho[0]["steps"], rho[0]["scalar"]

    state = SEED
    setup_scalar_adds = 0
    for _ in range(2 * (JUMPS + walks)):
        state, sample = word(state)
        setup_scalar_adds += scalar_additions(sample % ORDER)
    verification_scalar_adds = scalar_additions(d)
    total = REPORTED_LOCAL_ADDS + setup_scalar_adds + verification_scalar_adds
    producer = json.loads((Path(__file__).parent / "result_successor.json").read_text())
    result = {
        "schema": "b677-rho-count-replay/v1",
        "kind": "post-hoc source and transcript replay; no solver rerun",
        "input_sha256": {str(path.relative_to(ROOT)): digest for path, digest in INPUTS.items()},
        "rho_walks": walks,
        "rho_steps": rho[0]["steps"],
        "rho_logged_local_additions": REPORTED_LOCAL_ADDS,
        "rho_setup_and_restart_scalar_calls": 2 * (JUMPS + walks),
        "rho_setup_and_restart_scalar_additions": setup_scalar_adds,
        "rho_final_verification_scalar_additions": verification_scalar_adds,
        "rho_reconstructed_total_group_additions": total,
        "mitm_successor_group_additions": producer["group_additions"],
        "mitm_successor_build_additions": producer["build_additions"],
        "mitm_over_rho_reconstructed_additions": producer["group_additions"] / total,
        "mitm_build_over_rho_reconstructed_additions": producer["build_additions"] / total,
        "limitations": [
            "The rho report retains no raw group-additions counter for Arithmetic::scalar.",
            "The first nondegenerate folded collision verifies algebraically, so one final scalar check is charged.",
            "This corrects a fixed-seed diagnostic operation count; it is not a matched wall-time or statistical rho comparison.",
        ],
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
