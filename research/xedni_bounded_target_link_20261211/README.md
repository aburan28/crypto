# xedni bounded target-link relation (2026-12-11)

Path past the xedni lifting obstruction for relation finding: the missing object is a
**bounded independent target-link relation** — a primitive `a·P̂ + b·Q̂ = O` over the lift with
both coefficients nonzero, `max(|a|,|b|) ≤ 8`, non-torsion lifts, and reduction mod `p` extracting
the target-link scalar `m ≡ −a·b⁻¹ (mod q)`, verified by `[m]P = Q`.

- `REPORT.md` — the path: obstacle, missing-object definition, construction, executed evidence,
  falsification conditions, the frozen-corpus EXP contract, open obligations, KB receipts.
- `native/` — standalone Rust crate (exact bignum + rational EC group law + modular pre-filtered
  bounded dependence search + silent-cell generator + F_353 census controls + target-link
  pipeline). `cargo test --release`: 14/14. `cargo run --release`: all hard checks pass; writes
  `runs/raw-result.json`.
- `native/runs/` — the 2026-12-11 run output and raw result.

Tier: toy. Synthetic/toy parameters and the historical control pair only. No attack, no speed, no
rho comparison; `[pcc:unverified]` throughout. Conductor T-183, PR #7826.
