# BSGS order-finding unlock for the rank ladder

Task T-676, 2026-12-13. PR #8095. Removes the rank ladder's enumeration
ceiling.

**BSGS order-finding** (O(sqrt(p)), Hasse-validated) cuts 2^36 order
counting from ~43h to **12s** (~12,900x) and makes 2^40 feasible at **16s**.
Verified against exact enumeration (22/22 tests; generator order == N). The
rank ladder extends with full rank at both rungs: **2080/2080 at 2^36**,
**4104/4104 at 2^40**, descent 50/50 and rho 50/50 verified at each, every
decomposition re-checked by exact group law. The relation set is adaptive
(|S| = max(2000, 4*cols+100)); a zero column at 2*cols (2079/2080) is fixed
by 4*cols. 2^44/2^48 are now reachable; echelon cost is the next wall, not
order counting.

- `REPORT.md` — unlock, verification, both rungs, decision.
- `native/` — Rust crate; `cargo test --release` 22/22; P_EXP-parameterized.
- `native/runs/` — raw JSON (2^40; 2^36 in the report).

All values group-addition units, `[pcc:unverified]`.
