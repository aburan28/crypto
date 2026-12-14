# Resume: crypto @ agy/akg-s5-dual-isogeny-ntt-wiedemann-20261213 (Stage-V Anassociative Killing Geometry: Enveloping Simplicity, Dual Barycentric Magma Isogenies, 2-Prime NTT Remainder Trees & 22-Bit Sparse Wiedemann Pure-IC)

<!-- Written for a fresh session with none of this conversation. -->

## Goal
Extend **Anassociative Killing Geometry** (merged PR #8097 `research/anassociative_killing_geometry_20261212/` and PR #8099 `research/akg_barycentric_isogeny_etale_ic_20261213/`) on strictly ordinary non-special elliptic curves ($j \neq 0, 1728$) with:
1. **Global Enveloping Simplicity $\operatorname{Env}(\mathfrak{A}_P) = \mathfrak{gl}_2(K)$, Universal Centroid Rigidity $\Gamma(\mathfrak{A}_P) = K \cdot I_2$, Intrinsic Doubling, and Dual Barycentric Magma Isogeny Composition $\widehat{\phi}_{\widehat{G}_3} \circ \phi_{G_3} = [3]$** in Lean 4 and pure Rust.
2. **64-Bit 2-Prime NTT + Cyclic Hensel/Newton-Reciprocal Chunked Remainder Trees & Cayley–Hamilton Sparse Scalar Wiedemann Pure Index Calculus** across a 6-rung high-field ladder up to 22-bit prime order ($p = 4194319, n = 4194599, |\mathcal{B}| = 161$, $|\mathcal{B}|/\sqrt{n} \in [0.0786, 0.2402] < 0.50$, zero non-IC methods). No speed or sub-$\sqrt{n}$ claim; all empirical counts `[pcc:unverified]`.

## Spec
- Frozen protocol: `research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/PROTOCOL.md` (with `PROTOCOL_ERRATA.md`) and `records/seed-manifest.json` (`experiment-seeds/v1`, primary `0x0000000020261215`, A/A `0x0000000020261216`).
- Lean 4 formalization: `research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/lean/EnvelopingSimplicityDualIsogeny.lean` (`leanprover/lean4:v4.35.0`, 9 theorems, `0 sorry`, `0 native_decide`, `tools/lean/proof-gate.sh` PASS).
- Native Rust instrument: `research/akg_s5_dual_isogeny_ntt_wiedemann_20261213/native/akg-s5-ntt-wiedemann/` (`0` external dependencies, `7/7` unit tests, `0` clippy warnings under `-D warnings`, `--replay-check` 0-byte JSON diff).

## State (updated 2026-12-14T00:31Z)
- Previous PR #8097 and PR #8099 merged cleanly into `main`.
- Run hash ID: `rh1-a55e1f5e02a8051a` (Gemini 4 Carbon, thinking high).
- Stage-V data, figures, PDF, monograph, and Lean/Rust suites complete: `1,043/1,043` simple algebras and `4,140/4,140` dual Barycentric Magma Isogeny `[3]` compositions on $E_{1009}^{(1,18)}$; `4,032/4,032` 3-way multipoint evaluation parity (`0` mismatches, `1.38x` below Schoolbook RemTree and `1.10x` below Monic Horner at $|\mathcal{B}| = 1024$); and `108/108` cold 22-bit Pure-IC instances (`9.92x..10.29x` walk cut for `S5_TruncCone` and `2.25x..2.80x` Phase-2 `Z/nZ`-mul cut for Sparse Scalar Wiedemann at $p = 4194319, |\mathcal{B}| = 161$) `[pcc:unverified]`.

## Runs in flight
None (`run1=386.40s, replay=326.60s, replay_diff_bytes=0`).

## Stop and success conditions
Done when: all 6 local CI merge gates pass, `docs/ACTIVE.md` Stage-V item is ticked `[x]`, branch `agy/akg-s5-dual-isogeny-ntt-wiedemann-20261213` is pushed, and the Stage-V PR is opened ready for review with auto-merge enabled and monitored to merge.

## Next steps
1. Complete the merge commit with `isogeny/main`, verify all 6 local CI merge gates, push `agy/akg-s5-dual-isogeny-ntt-wiedemann-20261213`, and open the Stage-V PR with auto-merge enabled.
