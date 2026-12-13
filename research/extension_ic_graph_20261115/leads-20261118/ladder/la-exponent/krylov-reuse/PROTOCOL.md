# LA Krylov-vector-reuse protocol (defer-arm follow-up, constant-factor)

Frozen 2026-12-11, before any measurement. Every number here is `[pcc:unverified]`.
This is a follow-up to the defer lever (la-exponent/PROTOCOL.md), which landed as a
protocol success. It attacks the residual, not the fallback inflation.

## 1. Question

The defer arm's residual LA cost is the W8 kernel at the certifying checkpoint. The
kernel runs `apply_a` (a sparse SpMV, `work::words(1)` per nonzero) over ~3n matvecs:
once in the 2n-step Krylov sequence (which forms `A^j·b0` but keeps only the scalars
`<A^j·b0, u>`), and again in the kernel reconstruction (which rebuilds the same
`A^j·b0` powers to form `x = sum c_j A^j b0`). The reconstruction's pass recomputes
vectors the Krylov loop already formed.

**The hypothesis: saving the Krylov vectors during the sequence pass and reusing them
in the reconstruction — deleting the redundant `apply_a` pass — reduces the LA cost
without changing the certified rank or the output.**

## 2. Intervention

In `cryptanalysis/jv_sparse_markowitz.rs` (the W8 `check`), within the `for mode in
0..2` loop:

1. Before the Krylov sequence loop, allocate `krylov_saved: Vec<Vec<u64>>`.
2. In the loop, at each step, push a clone of the current Krylov vector `w` (which at
   the top of step `j` is `A^j·b0`).
3. In the reconstruction, use `krylov_saved[j]` in place of the recomputed `cur`
   (which at iteration `j` is also `A^j·b0`), removing the per-iteration `apply_a`.

The accumulation (`sum c_j A^j b0`) is unchanged; only the redundant recomputation of
`A^j·b0` is removed. The Krylov vectors `A^j·b0` are mode-independent (they depend only
on the operator and `b0`, not on the projection `u`), so the saved vectors are valid
for the current mode. `deg_l <= n <= 2n`, so `krylov_saved` (2n vectors) covers the
reconstruction's needs.

## 3. Measurement

Defer+Krylov arm vs the defer arm (`l1c1_cost.defer`), same targets/seeds/flags.
Primary metric: R_linear_algebra (defer+Krylov / defer) per size. Correctness control:
dexact+quotient bytes identical.

## 4. Controls

- **Correctness control**: the dexact+quotient bytes must be identical between the
  defer+Krylov and defer arms at every size (the algorithm and output are unchanged;
  only the redundant recomputation is removed).
- **A/A determinism**: same seeds -> same costs.

## 5. Success and stop criteria

- **Success**: R_linear_algebra < 1 at the largest size, with the correctness control
  exact.
- **Stop**: if the output changes at any size, the intervention is not safe there;
  record it and fall back.

## 6. What this does not claim

- It does not change LA's exponent (a constant-factor reduction). The cube-root target
  still requires a structural exponent cut.
- It does not rank against rho.

## 7. Reproduction

The instrumented tree is at
`/home/adamburan/work/scratch-cuberoot/el/chainCB-ladder/mini23`. The Krylov reuse is
applied to the scratch tree's `jv_sparse_markowitz.rs` (the defer intervention is also
present). Built with `cargo +1.98.0 build --offline --locked --release`. The run command
is the defer arm's run command with the defer+Krylov binary.
