# dev — bwiedemann F5 harness

`[pcc:unverified]`.

## Why these choices

- **Canonical instrument, not a fresh BM.** A hand-rolled matrix BM risks a
  subtle bug that would wrongly judge a merged result. Instead we drive the
  repo's own `block_wiedemann.rs` (σ-basis generator, built-in op counters),
  pinned by sha256 and compiled via `#[path]`, so the matrix-BM is canonical
  code and `generator_mults` is its own count.
- **N = 70 is t0000's δ.** The recorded quotient dimension for the p1009
  l1c1-cost targets is δ = 70 (303/315 recorded `delta` values; 64 appears for
  a few). `generator_mults` depends only on `(N, m, n)` — it is the same for
  every `mat_seed` to within the tie-breaking in pivot selection (observed
  variance ≈ 0) — so N = 70 reproduces t0000's matrix-BM cost exactly; the real
  per-target sequences are unnecessary for this count. We still sweep N ∈
  {64,70,76} to show the verdict is not an artifact of one size.
- **Density k ≈ 17/row** matches the record's ≈ 1.1e3 nonzeros (current Krylov
  ≈ 1.63e5 macs / 2N matvecs ≈ 1.16e3 macs/matvec ≈ nnz). Only the matvec term
  depends on density; the matrix-BM term does not. k ∈ {12,24} bound the
  density sensitivity of the matvec-weighted ratio.
- **Singular matrices (zero row-sum).** `kernel_vector` is a kernel-finder; a
  zero row-sum puts the all-ones vector in the kernel so it always terminates
  and returns `BwStats`. The σ-basis cost for a singular matrix of dim N with a
  tiny kernel equals the generic minpoly case (`generator_degree ≈ N-1`,
  observed 69 at N = 70), which is the cyclic case t0000 is in (the record's
  `functionals_tried` succeeds).

## Files

- `harness/Cargo.toml`, `harness/src/main.rs` — the driver (computes nothing;
  prints `BwStats` as JSON lines).
- `out/raw.jsonl` — a dev run (copied to `../runs/raw.jsonl` for the record).
- `REDTEAM.md` — self-adversarial notes on this prototype.
