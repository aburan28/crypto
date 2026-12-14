# Resume: crypto @ agy/akg-barycentric-isogeny-etale-ic-20261213 (Stage-IV Anassociative Killing Geometry: Barycentric Magma Isogenies & Cone-Batched Étale-CRT Pure-IC)

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Extend **Anassociative Killing Geometry** (merged PR #8097, `research/anassociative_killing_geometry_20261212/`) with:
1. **Functorial Barycentric Magma Isogenies** $\star_P^{(G_\ell)} = \star_P + \sum_{T \in G_\ell\setminus\{\mathcal{O}\}}(\star_{P\oplus T} - \star_T)$ and $\operatorname{Gr}(4, W_7)$ coboundary transport on strictly ordinary non-special elliptic curves ($j \neq 0, 1728$).
2. **Étale-CRT Idempotent Basis & Cone-Batched Pure Index Calculus** in Lean 4 and standalone pure Rust (`research/akg_barycentric_isogeny_etale_ic_20261213/`), resolving PR #8097's arity-3 polynomial-cost inversion across a 6-rung ladder up to 18-bit prime order ($p = 262147, n = 262111, |\mathcal{B}| = 63$, $|\mathcal{B}|/\sqrt{n} \in [0.123, 0.357] < 0.50$, zero non-IC methods). No speed or sub-$\sqrt{n}$ claim; all empirical counts `[pcc:unverified]`.

## Spec
- Frozen protocol: `research/akg_barycentric_isogeny_etale_ic_20261213/PROTOCOL.md` (with `PROTOCOL_ERRATA.md`) and `records/seed-manifest.json` (`experiment-seeds/v1`, primary `0x0000000020261213`, A/A `0x0000000020261214`).
- Lean 4 formalization: `research/akg_barycentric_isogeny_etale_ic_20261213/lean/BarycentricIsogenyEtaleCRT.lean` (`leanprover/lean4:v4.35.0`, 12 theorems, `0 sorry`, `0 native_decide`, `tools/lean/proof-gate.sh` PASS).
- Native Rust instrument: `research/akg_barycentric_isogeny_etale_ic_20261213/native/akg-etale-ic/` (`0` external dependencies, `6/6` unit tests, `0` clippy warnings under `-D warnings`, `--replay-check` 0-byte JSON diff).

## State (updated 2026-12-13T19:03Z)
- Previous PR #8097 (`agy/anassociative-killing-geometry-20261212`) passed all GitHub CI checks and auto-merged into `main` at `2026-12-13T18:57:11Z` (`f16d49717ba`).
- Run hash ID: `rh1-a55e1f5e02a8051a` (Gemini 4 Carbon, thinking high).
- Stage-IV data, figures, PDF, monograph, and Lean/Rust suites complete: `5,922/5,922` Barycentric Magma Isogeny algebras and `23,688/23,688` $W_7$ coboundaries across $\ell \in \{3, 11, 23, 43\}$; `3,000/3,000` 3-way algebraic parity (`0` failures, `15.93x..46.66x` per-candidate polynomial `FPM` reduction); and `240/240` cold 6-rung Pure-IC instances (`4.25x..37.02x` walk cut and `11.70x..43.59x` cold `FPM` cut for `S4_Arm4` vs `S3_Arm1`) `[pcc:unverified]`.

## Runs in flight
None (`run1=58.70s, replay=58.57s, replay_diff_bytes=0`).

## Stop and success conditions
Done when: all local merge gates pass, `docs/ACTIVE.md` Stage-IV item is ticked `[x]`, branch `agy/akg-barycentric-isogeny-etale-ic-20261213` is pushed, and the Stage-IV PR is opened ready for review with auto-merge enabled.

## Next steps
1. Run local CI gates, commit Stage-IV artifacts + session log + `.resume/RESUME.md`, and tick `docs/ACTIVE.md`.
2. Push `agy/akg-barycentric-isogeny-etale-ic-20261213`, open Stage-IV PR on `isogeny-labs/crypto`, enable auto-merge, and report status.
