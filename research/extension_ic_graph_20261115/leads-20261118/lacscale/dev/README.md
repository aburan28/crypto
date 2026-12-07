# lacscale dev record (dev, not frozen)

Lane `lacscale`, 2026-12-03. Development record only: nothing here is a frozen
measurement, and every number is [pcc:unverified]. `PROTOCOL.md` in this
directory is a draft proposal, not a frozen protocol (no `SOURCES.sha256`).

## The change

`patch_lacscale.py` (sha256 `d1e40c83…cc7e8`) patches
`src/run50/jv_sparse_kernel.rs` of the ladder/rankskip tree (input sha256
`27c5b011…a7fbe`, equal to the ladder build's file). Active only with
`LACSCALE=1` and only on the `LASMALL=1` operator (`Op::S`).

The Lanczos operator is M = C Aᵀ D A C (C column weights, D row weights). The
loop tracks u = C w instead of w:

| plain loop | lacscale loop | why equal |
|---|---|---|
| image = M w | t = Aᵀ D A u, s = C² t (so s = C·image) | M w = C t |
| d = w·(M w) | d = u·t | C diagonal |
| α₀ = image·image | α₀ = t·s | (Ct)·(Ct) = t·C²t |
| proj₀ = b·w | proj₀ = (C⁻¹b)·u | b·C⁻¹u |
| β = d·d_prev⁻¹ | same | unchanged |
| w' = image − αw − βw_prev | u' = s − αu − βu_prev | multiply by C |
| x += proj·w; h = C(x − shift) | x' += proj·u; h = x' − C·shift | x' = Cx |
| stop if w = 0 / w' ≠ 0 at dim | same on u | C invertible (weights drawn nonzero, l prime) |

All arithmetic is exact mod l, so every scalar (d, α, β, projection), every
refusal and the kernel h are equal, not just close.

## Review of the counting (honesty)

- Per iteration, plain `SmallNormal::apply` + `transpose` charges `2n` column
  scalings; `normal_raw` charges none and the loop charges `n` for s = C²t.
  Every other batch (row weights, big entries, small-entry additions, dots,
  x update, next vector) is charged exactly as in the plain loop. Net per
  iteration: `n` products and `4n` words fewer.
- Per attempt setup is charged: u = C b (n products), C² (n products, n
  fixed setups), C⁻¹ b by one batched inversion (4n products, 1 inversion,
  hooked by `inv_mod`), `3n + 5n` words. The final `C·shift` is charged
  as `n` products + `n` additions, as the plain `C(x − shift)` is.
- The b vector (transpose + apply(shift)) is still computed by the plain code
  and charged.
- Nothing uncounted was found. The words charge is slightly conservative
  (setup words `3n` extra).

## Dev checks (this copy: `wf-lacscale` scratch, dev tree `prof-dev/mini23`)

Build: `cargo build --release -j 2` and `cargo test --release --lib`, toolchain
1.98, offline/locked. Dev binary sha256 in `results/hashes.sha256`.

1. Unit tests (`results/unit_tests.log`): the 4 existing
   `run50::sparse_kernel::tests` pass with no flags, with `LASMALL=1`, and
   with `LASMALL=1 LACSCALE=1`.
2. New dev test (`dev_test.rs`, appended to the test copy only): 50 random
   sparse matrices (moduli 101, 1009, 65537, 263807419614139553, 2⁶¹−1;
   n = 5–150; ~70% ±1/±2/±3 entries; half with an empty column), each solved
   in a child process with `LASMALL=1` and `LACSCALE=0` / `1`. The serialized
   `ResultRow` without `counts` (method, kernel, certificate, every attempt's
   weights, iterations, refusal and every step) is string-equal on all 50
   (19 certified, 31 refused). Products: 8,637,077 → 7,945,324 [pcc:unverified].
3. Pipeline pairs (`run_dev.sh`, `compare.py`; X = dev binary without
   LACSCALE, Y = same binary with `LACSCALE=1`):

| target | flags | dexact / quotient | summary outside phases, rank_checks, wall | rank results outside counts | non-LA phases | LA X → Y (bitops) | R_LA | R_front | R_total |
|---|---|---|---|---|---|---|---|---|---|
| p1009 t0000 (l1c1-collect seed) | fqkara arm B (…QUADTAB FQKARA) | identical | equal | equal (1 check) | equal | 1.0466e11 → 9.434e10 | 0.901 | 0.991 | 0.997 |
| p1511 t0000 (ladder-collect seed) | ladder + RANKSKIP | identical | equal | equal (1 check) | equal | 2.3392e11 → 2.1025e11 | 0.899 | 0.992 | 0.994 |
| p1511 t0022 (extra: failing check path) | ladder, no RANKSKIP | identical | equal | equal (2 checks, 4 attempts, 3 refused) | equal | 1.0729e12 → 9.639e11 | 0.898 | 0.965 | 0.977 |

All ratios [pcc:unverified]. Rank-check products ratio 0.890 on all three.
Arm X reproduces the committed outputs byte-for-byte and its phase bitops
exactly: fqkara run arm B t0000, rankskip run p1511-t0000, ladder run
p1511-t0022 (`X_vs_committed` in `results/cmp-*.json`). Kernel hashes X = Y
in each file.

## Reading

A constant-factor change of about 10% of linear-algebra bitops; LA is about
6% of the end-to-end p1009 cost, so end to end about 0.6% [pcc:unverified].
It does not change the LA exponent in l. The dev tree carries profiling
instrumentation and other gated patches (QSPLIT/DEGSKIP, RANKSKIP); a frozen
run must build from the rankskip build plus `patch_lacscale.py` only.
