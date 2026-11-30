# Protocol: m = 4 index calculus at the p^(2/5) balance on the a = −3, b = 40 Mersenne family

Frozen 2026-11-29 before any data was taken. Branch `claude/index-calculus-ecdlp-hr5zxn`,
draft PR #5556. Public synthetic curves only; no security claim. Every number produced
under this protocol is `[pcc:unverified]` unless a pcc claim is registered later.

## Question

Prime-field index calculus with four-point decompositions and a factor base of
B = Θ(p^(1/5)) x-coordinates reaches total cost Θ(p^(2/5)) if, and only if, the
four-point decomposition oracle costs p^(o(1)) per query with failed queries charged.
This study does not supply such an oracle. It measures the two halves of the balance
that do not depend on the oracle and that the lab has not measured at m = 4 on this
family:

1. **Yield.** Does the uniform model λ = 16·C(B,4)/N_eff for the expected number of
   index-distinct signed four-point decompositions of a uniformly random target hold on
   multiplicative-root x-bases (`x ∈ μ_n`, lift-valid) of the curves
   `E_K : y² = x³ − 3x + 40` over `p = 2^K − 1`, K ∈ {17, 19, 31, 61}, and do root bases
   differ from equal-size random x-bases? N_eff is the order of the subgroup the
   relations live in (N when no cofactor projection is used, r = N/h when the base,
   generator and targets are multiplied by the cofactor h).
2. **Rank and completion.** Do B + 16 relations obtained from four-point decompositions
   of known multiples of the generator have full column rank B modulo r, and does the
   resulting complete toy solve recover a planted logarithm?
3. **Generic oracle cost.** What does the honest generic 2+2 meet-in-the-middle oracle
   cost per target in counted group additions, measured, and how far is that from the
   per-trial budget that the matched rho reference leaves on the selected E40 curve?

The oracle question itself (item 2 of `docs/ACTIVE.md`) is treated analytically in
`REPORT.md`; nothing in this protocol can promote a mechanism.

## Instrument

One native Rust crate, `native/` (no external dependencies, `cargo build --release
--offline`, `-D warnings`), with the Mersenne field, affine curve arithmetic, group-order
computation by baby-step giant-step over the Hasse interval (K ≤ 31) or the certified
`#E = 7·329406144237565159` for K = 61, factor bases, the 2+2 oracle, relation
collection, dense rank and log recovery modulo r, descent, and a per-run JSON record.

Definitions fixed here:

- **Base.** `root(n)`: x = z^i, i = 0..n−1, z = g^((p−1)/n) for the least primitive root
  g of F_p, keeping the x with f(x) a nonzero square; y is the root with y ≤ (p−1)/2.
  `random(B, seed)`: xorshift64* stream from `seed`, x uniform in [0, p), accepted when
  f(x) is a nonzero square, until B distinct x. `ap(B, seed)`: P_i = [i]G0 for a seeded
  random point G0 (negative control: additive structure in the group).
- **Decomposition.** An index-distinct signed four-set {(i, s_i)} with
  s_1 P_i1 + s_2 P_i2 + s_3 P_i3 + s_4 P_i4 = R, s_i ∈ {±1}, all four indices distinct.
  Doublings and repeated indices are not decompositions. Each is reported once in canonical
  form (sorted indices) and re-verified by direct summation.
- **Oracle 2+2.** Table of all A = P_i + s P_j, i < j, s ∈ {±1} (B(B−1) entries, built
  once per base). For a target R, for every entry and both signs ±A, compute R ∓ A and
  look its x up in the table; a match with disjoint index pairs and matching y is a
  decomposition. Charged cost per target: exactly 2·B·(B−1) group additions (batched
  inversion is an implementation detail; the count is of curve additions, not field
  multiplications), plus the same number of table probes. Table build: B(B−1) additions.
- **Targets.** R_t = [a_t]G with a_t from a seeded stream, a_t uniform in [1, N_eff−1];
  G is a fixed point of order N_eff. In a projected run (h > 1), base, G and R are all
  multiplied by h first.
- **Group addition (GA).** One affine addition or doubling of distinct or equal points,
  including its field inversion. Scalar multiplications are charged by their additions.

## Cells and arms

| K | p | n (root) | B expected | targets T | arms |
|---:|---:|---:|---:|---:|---|
| 17 | 131071 | 102 | ≈ 54 | 400 | root, random×4, ap, A/A |
| 19 | 524287 | 171, 342 | ≈ 79, ≈ 171 | 400 | root, random×4, ap, A/A |
| 31 | 2^31−1 | 231, 462, 1023 | ≈ 115, ≈ 231, ≈ 511 | 20000, 4000, 400 | root, random×4, ap, A/A |
| 61 | 2^61−1 | 4950 (selected), 12810 | 2447, ≈ 6405 | as many as 60 min on 4 threads each allows; T recorded | root only, projected by h = 7 |

Random arms use seeds 101, 102, 103, 104 (and 105 for the A/A pair 104/105), B equal to
the root arm's B in the same cell. Cofactor projection is used whenever N has a cofactor
h = N/r > 1, with r the largest prime factor of N; the unprojected yield is also recorded
at K = 61 by checking each hit for exact equality in the full group. Planted controls: 16
targets per cell of the form R = s_1 P_a + s_2 P_b + s_3 P_c + s_4 P_d with seeded
distinct indices and signs; the oracle must return the planted set.

## Preregistered predictions

- **P1 (uniform model).** For every arm and cell, the mean number of decompositions per
  target lies within three Poisson standard errors of λ = 16·C(B,4)/N_eff, and the
  variance-to-mean ratio of the per-target counts lies in [0.8, 1.2] for cells with
  λ·T ≥ 100. Root and random arms do not differ by more than three standard errors of the
  difference.
- **P2 (rank).** B + 16 relations give rank B modulo r for root and random bases in every
  cell with K ≤ 31.
- **P3 (completion).** The complete toy solve (relations, rank-B solve, descent of a
  planted Q = [k]G by decomposing [c]Q + [d]G) recovers k in every K ≤ 31 root cell, with
  every base log verified by scalar multiplication.
- **P4 (controls).** Every planted target returns at least one decomposition containing
  the planted set. The `ap` arm returns zero decompositions on uniformly random targets
  in cells where 4B ≪ N_eff. The A/A pair differs by less than three standard errors.
- **P5 (E40).** With T targets, the root arm at n = 4950 (B = 2447) observes a number of
  projected decompositions whose exact Poisson 95 % interval contains 7.24×10⁻⁵·T
  (λ = 16·C(2447,4)/r); at n = 12810 it contains 16·C(B,4)/r · T with the measured B.
  Each hit is replayed in the full group and classified as an exact relation or a
  7-torsion-projected relation.
- **P6 (cost).** Counted GA per target equals 2B(B−1) exactly in every run; wall time per
  target on this host is recorded as information, not as a benchmark.

## Falsification and kill criteria

- P1 failing for the root arm but not the random arms in two or more cells is a finding
  (structured enrichment or depletion), to be reported and investigated, not hidden.
- P2 failing by more than one dimension in two or more cells is a finding on dependent
  decomposition relations.
- P4 failing is an implementation error: fix, record the fix, rerun the cell.
- The E40 runs stop at the wall-time budget whatever the hit count; a zero count is
  reported with its interval, not re-run until a hit appears.
- Nothing measured here can show an improvement over rho; the comparison in the report is
  the distance remaining, in the lab's units.

## Resources and artifacts

4-vCPU, 15 GB container; no external host. Raw outputs: `out/<cell>-<arm>.json` and
`out/e40-*.jsonl`, hashed in `SHA256SUMS`. Analysis: `REPORT.md`, `reports/*.svg`,
`REPORT.pdf`. Python is used only to lay out recorded values into SVG and to render; every
number comes from the native binary.
