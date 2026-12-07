# dev/REDTEAM — self-adversarial notes (bwiedemann F5)

`[pcc:unverified]`. Threats to the "c4 is a net loss" conclusion, and why each
leaves the verdict standing.

## R1. Is the σ-basis the matrix BM F5 meant, or an inflated one?

`block_wiedemann.rs` uses the **quadratic** σ-basis (its own doc notes a
subquadratic polynomial-matrix generator is "not implemented"). This is the
fair generalization of the pipeline's **quadratic** scalar Berlekamp–Massey; a
subquadratic matrix BM only pays off at large N and would not be used at
N = 70. So the quadratic σ-basis is the correct instrument. A subquadratic
variant could lower the m=6 matrix-BM, but it is +2.0e5 macs over break-even —
far more than subquadratic constants recover at N = 70. **Verdict stands.**

## R2. Does the σ-basis(1,1) baseline bias the comparison?

Yes, in the block's favour: σ-basis(1,1) BM (≈ 2.07e4 macs) is looser than the
pipeline's tight scalar BM (≈ 8.3e3 macs). The headline m=6 loss is measured
against F5's **own** break-even (7.4e4) and in the record's tight units, so the
bias does not touch it. The only place the bias matters is the small-m near-
wins (m=2,3), which we explicitly discount because they sit inside the ≈ 1.2e4-
mac baseline slack. **Verdict stands; the small-m claim is withheld.**

## R3. Is N = 70 right, and does the verdict depend on it?

δ = 70 is the recorded quotient dimension. The sweep N ∈ {64,76} gives the same
ordering (m=6 R_kb ≈ 1.91–1.93), so the verdict is not an artifact of N = 70.
The matrix-BM/matvec balance tilts *further* against the block as N grows
(σ-basis ~ (m+n)·m·L·δ grows more steeply than the matvecs), so larger real instances
only strengthen the loss. **Verdict stands.**

## R4. Matvec ratio and functional-read (projection) accounting.

The matvec ratio 0.608 is structural (sequence-length ratio) and matches F5's
9.4e4-vs-1.63e5 Krylov. The m=6 block also reads 6 functionals per round
(projection 6×), which F5 folded into "Krylov"; we count it explicitly and it
adds ≈ 2.7e4 macs — a further cost against the block, not for it. Omitting it
would still leave c4 a loss. **Verdict stands.**

## R5. Could a different right-block n > 1 help?

n > 1 raises matvecs (n per round) and the σ-basis size (s = m+n); it is aimed
at parallel wall-time, not serial op count. For a serial op-count reduction it
cannot reduce below the n = 1 serial cost. Not pursued; out of scope for F5
(which is n = 1, m = 6).

## R6. Generic vs the real t0000 system.

`generator_mults` is deterministic in `(N,m,n)` (variance ≈ 0 across 8 seeds),
and t0000 is cyclic (full-degree minpoly). So the generic count equals t0000's.
A degenerate (non-cyclic) t0000 would only *lower* δ-effective and the matrix
BM, never raise the matvec saving enough to flip the sign. **Verdict stands.**

## Residual limitations (stated, not resolved here)

- No run on the real extracted t0000 sequences (unnecessary by R6, but a
  belt-and-braces extraction would need the full jv_cover build; deferred).
- The record's tight-BM and Krylov macs are taken from `estimates.json`
  (marked measured there), not re-measured in this lead.
