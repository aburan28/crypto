# Gate battery evidence — round 3 run (disk-capable session)

`gate_battery_p17.jsonl` — the round-1 fake-resistant gate (../g3_p2_toy_gate_20261206/PROTOCOL.md)
applied to the genuine Smith `(2,2,2)` P2 map, run 2026-12-09 on this host
(the authoring session's blocker was the session disk allowance; the
dependency package-name defect and the T6-chain admission fixes are in the
harness, committed on branch `g3-p2-round2-native-20261209`).

## Run

```
cargo run --manifest-path research/g3_p2_toy_gate_20261206/harness/Cargo.toml -- 17
```

- Curve (Smith-positive, admitted): `f = x^7 + 4x^6 + 0x^5 + 7x^4 + 10x^3 + 4x^2 + 8x + 12`
  over `F_17` (little-endian `[12,8,4,10,7,0,4,1]`), `#J_H = 7278 = 6 * 1213`
  (`r = 1213` prime, `h = 6 <= 64 < r` — `planted()` admits), 18 usable points.
- Seed: `SEED = 20261209` (frozen in the harness); deterministic — the curve
  search does a full T6 dry-run and the T6 arm re-runs the same chain.

## Verdicts

| arm | record | verdict |
|---|---|---|
| GENUINE Smith Ψ | `genuine.T2T3T5`: additivity 64/64, annihilated 64/64, two-torsion 1/1, nonzero images 64 | **PASS** |
| GENUINE Smith Ψ | `genuine.T1T4`: image is a Pic(X) class, rng-independent | **PASS** |
| GENUINE Smith Ψ | `genuine.T6`: planted k = 320, r = 1213, recovered = 320, certified = true, group_ops = 65, exhausted = false | **PASS** |
| FAKE-F (abstract D↦D+K) | `fakeF`: emits no Pic(X) class | **REJECT at T1** |
| FAKE-F'' (group-iso table) | `fakeFpp`: passes group gates; construction cost Θ(#J_H) = Θ(p³) enumeration vs poly(log p) | **REJECT on cost** (stub; full enumeration wiring deferred — the separation is the cost argument of ROUND2_FINDINGS.md §2) |

## Status

Round-3 deliverable (a) of `../g3_p2_toy_gate_20261206/ROUND2_FINDINGS.md` §4:
**built + run on a disk-capable session** — the gate battery produces JSONL
evidence and the gate verdicts. `[pcc:unverified]` (no pcc claim yet; the
validator/replay pass is owed with increment 5).

Open: (b) the affine-type P2 (theta `(2,2,2)` evaluation — increment 4b of
`../../g3_p2_toy_gate_round2_20261209/README.md`), which is the owning lane's
actual Open frontier and remains unbuilt; the FAKE-F'' full enumeration
wiring.
