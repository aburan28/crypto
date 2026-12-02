# Protocol: small-CM non-unit endomorphism eigenvalue orders (frozen 2026-12-02, before data)

Lead #11 `LEAD-STR-small-cm-disc-nonunit-endo`. Policy `isogeny-labs/experiment-seeds/v1`.

## Question
For ordinary E/F_p with an endomorphism alpha in O_K (D_K in {-3,-4,-7,-8,-11}) of norm n in {2,3}
(no element of norm 2 or 3 exists for D = -19; recorded, not enumerated beyond n = 5 as an extra),
acting on a cyclic rational subgroup <P> of prime order r as a scalar lambda, can ord_r(lambda) be
small beyond the automorphism orders {1,2,3,4,6}?

## Derived claim to test (D1)
lambda is a common root mod r of f(x) = x^2 - Tr(alpha) x + n and x^k - 1, so
r | Res(f, x^k - 1) = N(alpha^k - 1), a nonzero integer (|alpha^k| = n^{k/2} != 1), hence
r <= (n^{k/2} + 1)^2. More generally lambda^k in mu_w(F_r) (w = |O_K^*|) forces r | N(alpha^{kw} - 1).
Prediction P1: zero instances violate r <= (n^{k/2}+1)^2. Prediction P2: for r > 784 no non-unit
instance has k in {1,2,3,4,6}. Prediction P3: small k (<= 64) beyond Aut DOES occur, but only for
r <= (n^{k/2}+1)^2 (toy counterexamples, not a fold for cryptographic r).

## Instrument (native Rust, `enum_orders.rs`, rustc -O, no dependencies)
1. Exhaustive: every prime 5 <= p < 2^20 split in K; every (t, v) with t^2 + |D| v^2 = 4p; every prime
   r >= 5, r != p, r | p + 1 - t; every alpha with a^2 - D b^2 = 4n (all associates and conjugates).
   Eigenvalue on E(F_p)[r]: s = (2 - t)/v mod r (image of sqrt D with pi = 1), lambda = (a + b s)/2;
   if r | v both roots of f mod r (flagged). k = ord_r(lambda). For k <= 60, exact i128 check that
   N(alpha^k - 1) != 0 and r | N(alpha^k - 1).
2. Curve-level check (independent of the ring map): for a seeded sample of instances per (D, n) build
   E with j = j(D), choose the twist with [N]Q = O, compute every rational kernel of order n by Velu,
   keep those whose codomain is isomorphic to E over F_p, compose with the isomorphism, and check that
   psi(P) = [lambda']P for lambda' among the predicted eigenvalues of norm-n elements. Mismatches must be 0.

## Controls
- Positive: units (n = 1) for D = -3, -4 must give k | 6 and k | 4 on every instance; replicate the prior
  study's D = -11, p = 2137, t = -23, r = 2161, k = 27 and D = -7, p = 2137, r = 557, k = 556
  (`research/small_de_endo_fb_20261112/RESULTS.md`).
- Null: for every instance an independent uniform lambda' in F_r^* (SplitMix64 stream "null", seed below);
  same order routine. Shows the order detector sees small orders when they are allowed.
- A/A: the whole run twice with the same seed; output SHA-256 must match.

## Seeds (frozen)
MASTER_SEED = 0x5CA1AB1E20261202. Streams: null = MASTER ^ 0x01, curve-sample = MASTER ^ 0x02,
point = MASTER ^ 0x03 (SplitMix64). Curve sample: 60 instances per (D, n), r >= 101.

## Limits
Local, single process, < 10 min, < 1 GB. No cloud.
