# Higher rank rungs with BSGS: sparse echelon, and the real wall

Task T-680, 2026-12-13. PR #8100. Follow-up of T-676 (BSGS unlock).

**Breakthrough: sparse Gauss-Jordan elimination.** The relation matrix has m
nonzeros per row, but the lane's `echelon` is dense. `sparse_gauss_jordan`
works only on the nonzeros and reports fill-in. Verified at 2^36: rank
2080/2080, **fill-in width 525 (vs cols 2080 -- bounded)**, descent 50/50,
rho 50/50, identical to the dense run. 24/24 tests (rank matches dense on 30
random matrices; planted system recovered).

**The real wall at 2^44 is not the echelon.** Phase timing: BSGS curve search
100s, **split-table construction 527s**, then relation collection (timed out
at 1500s before the echelon). The wall is construction (O(cols^2) states with
heap-allocated witnesses) + collection, not linear algebra. The next
breakthrough is compact witness storage, not a faster solver. A full 2^44 run
is in the background.

- `REPORT.md` — breakthrough, wall diagnosis, measurements, decision.
- `native/` — Rust crate; `cargo test --release` 24/24; P_EXP-parameterized.
- `native/runs/` — raw JSON (2^36 sparse; 2^44 pending).

All values group-addition units, `[pcc:unverified]`.
