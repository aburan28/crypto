# g3-p2-gate harness (round 2, uncompiled here)

Applies the round-1 fake-resistant gate (../PROTOCOL.md) to the genuine Smith
`(2,2,2)` P2 map (`crypto_lib::cryptanalysis::smith_isogeny::SmithIso`) and to
the homomorphism-on-G fake, at toy `p`.

**Status: not compiled or run in the authoring session** — `crypto_lib` exceeds
the session disk allowance (../ROUND2_FINDINGS.md §3). No `[pcc]` claim attaches
to this code until a disk-capable session builds and runs it (round 3). The
uncertain import paths (`SplitMix64`, `QIcParams`) are flagged in `src/main.rs`
and must be confirmed on first compile.

Run (disk-capable session):

```
cargo run --manifest-path research/g3_p2_toy_gate_20261206/harness/Cargo.toml -- 11
```

Arms and expected verdicts: GENUINE Smith `Ψ` → PASS (T1–T6 + cost);
FAKE-F (`D↦D+K`) → REJECT at T1 (no Pic(X) class); FAKE-F'' (group-iso table) →
REJECT on cost (Θ(#J) preprocessing; stub, full wiring in round 3).
