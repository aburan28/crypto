# Twist-only fraction of prime-order genus-3 curves above p = 47, native chi_18 label: protocol

This protocol was frozen on 2026-12-04 before any data above p = 47; the hashes are in `frozen.sha256`. Every number produced under it has standing `[pcc:unverified]`: one host, no pcc claim filed.

Cube-root goal item 3 (`docs/ACTIVE.md`). The owner approved the native port planned in `research/g3_affine_isogeny_points_20261202/PLAN_NATIVE_CHI18.md` (#6694). It continues `research/g3_affine_twist_20261121`, the "reference", whose protocol, criterion and limits carry over unchanged unless this file says otherwise.

## Question

H: y^2 = f(x), with f monic irreducible septic over F_p and #J(F_p) prime. Exactly two affine-type Lagrangians L_1, L_2 of J[2] are Frobenius-stable. Each B_i = J/L_i is either:
- the Jacobian of a plane quartic over F_p ("Jacobian"),
- the quadratic twist of one ("twist"), or
- degenerate (chi_18 = 0).

At p ≤ 47 the reference found:
- r = 0.516 [0.491, 0.541] Jacobian per non-degenerate codomain;
- coverage 606/800 = 0.758 [0.727, 0.786], the share of curves with at least one Jacobian codomain;
- twist-only 194/800, the share of curves with none. This counts both-twist curves and curves with one twist and one degenerate codomain.

**Does coverage persist at larger p?**

## Instrument

- `native/` is the crate `g3chi18`, Rust with no dependencies. It ports:
  - the reference's `fpeval.py`, `run.py` and `smith.py`;
  - `research/g3_transfer_gates_20261120/census.py`, the census and #J from N1, N2 and N3.
- The frozen formulas are the reference's `formulas/f_001000.json` (affine), `f_110111.json` (second affine formula) and `f_000000.json` (pair type, control). They are used unchanged.
- **G1, done before this freeze:** `validation/g1_main.json` and `validation/g1_control.json`. Every recorded reference row is reproduced exactly:
  - main: 1,600 rows and 1,680 S_L values; 800 curves' N1, #J and P; 160 second-formula values; the three invariance flags;
  - control: 5,027 S_L values; 5,040 Smith rows, with the n_maps and symbol sets.
- **N3 shortcut:** χ(f(x)) is constant on Frobenius orbits, and Frobenius acts on F_{p^3}/F_p without nonzero fixed points. So N3 sums one coset per orbit, times 3, plus the F_p line. This equals the full sum on 80 random septics at p = 17, 47, 101 and 251 (`validation/selftest_count.jsonl`), and the p = 509 rows are byte-identical to those from the unreduced counter.
- **Label:** `s = kappa_p * chi(f(t)) * chi(S_L)`; s = +1 means Jacobian, s = -1 twist, and S_L = 0 degenerate.
- **kappa_p:** set to `chi_p(-1)`. This is the reference's post-hoc calibration, preregistered here as prediction P0 and tested by the control at every prime.
- **Field size:** p < 563, because |F_{p^14}| must stay below 2^128.

## Population

| scale | p ≡ 1 (mod 8) | p ≡ 3 | p ≡ 5 | p ≡ 7 |
|---|---|---|---|---|
| S1 (about 100) | 97 | 107 | 101 | 103 |
| S2 (about 250) | 241 | 251 | 229 | 239 |
| S3 (about 500) | 457 | 499 | 509 | 503 |

- **Main arm:** at each of the 12 primes, 200 prime-order curves with seed 20261204, giving 400 codomains per prime and 4,800 in total.
  - Curves are drawn by rejection on irreducibility (Rabin) and on primality of #J. The Weil-bound and integrality check on P must pass for every draw, or the run aborts.
  - Per curve and kernel, one t is drawn uniformly from F_p.
  - The first 10 curves per prime also get a second t, plus the invariance checks.
- **A/A arm:** seed 20261205, 200 curves each at p = 101, 251 and 509 (one prime per scale), with the same code. It is reported separately and never pooled with the main arm.
- **Control:** 6 split even models per prime, all 105 pair-type kernels, seed 20261204, the same as the reference control.

### Seeds and streams (policy `isogeny-labs/experiment-seeds/v1`)

Every random choice comes from a splitmix64 stream keyed by (seed, p, stream id):
- main: 1 curves, 2 the K2 nonsquare m, 3 the choice of t, 4 the invariance checks;
- control: 11 curves, 12 the second σ, 13 the tower.

The stream definitions are in `native/src/main.rs::stream`. The streams are logical and do not depend on the process or thread. The main and A/A seeds share no stream.

## Gates (every one is reported; a failure is reported, not hidden)

- **G2:** S_L lies in F_p for every stable kernel (main) and every control kernel with a value. On the checked curves:
  - the fresh fourth-root choice, ζ8 → ζ8³, a second σ and the second affine formula all give the same S_L;
  - the label is the same at both t (model independence).
- **G3, control self-consistency:** the two σ per control kernel give the same value.
- **Control calibration, per prime:** the pass rule is the reference's.
  - Population: kernels with at least one rational trigonal map, consistent Smith symbols, and S_L ≠ 0.
  - The agreement between χ(c)·χ(S_L) and the Smith symbol must be 100% (kappa_p = +1) or 0% (kappa_p = -1), over at least 50 kernels.
  - **P0:** the kappa_p found equals χ_p(-1) at every prime.
  - If calibration fails at a prime, that prime's main arm is reported uncalibrated and left out of pooling.
- **G4, A/A:** at each A/A prime, the main and A/A coverage intervals overlap.
- **G5, independent replay:** a second implementation, written by a separate agent without sight of `native/`, recomputes S_L and the label for every codomain of the first 50 main-arm curves at p = 101, 251 and 509. It starts from the recorded (p, f, L_subsets, t). The gate passes if they agree on all 300 codomains.

## Statistics

- **Per prime, per scale (S1, S2, S3) and pooled:**
  - r = #Jacobian / #(Jacobian + twist);
  - coverage = #curves with at least one Jacobian codomain / #curves;
  - twist-only fraction = 1 - coverage;
  - degenerate rate per codomain;
  - the 2×2 table of the two labels per curve (curves with both codomains non-degenerate), and the independence prediction 1 - (1 - r)².
- **Intervals:** Wilson 95% throughout.
- **Persistence decision (primary, frozen):**
  - Coverage **persists** if the pooled coverage interval over the 12 primes overlaps the reference interval [0.727, 0.786], and no scale's interval lies entirely outside it.
  - It **drops** if the pooled interval lies entirely below 0.727, and **rises** if entirely above 0.786.
  - Anything else is reported as **mixed**, with the per-scale intervals.
- **P1 (prediction):** r lies in [0.35, 0.65] at every scale, and both labels occur at every prime.
- **Exploratory:** r against N1/(2p+2), as in the reference's binning.

## Compute and constraints

- Local, single-threaded per prime, at most 4 primes at once on the 4-vCPU session host. This is a development host, not an L2 measurement; nothing here is a timing claim.
- Wall time is recorded per curve and is not analysed.
- Write access only under `research/g3_twist_fraction_native_20261204/`.
- The resume note is `.resume/RESUME.md`. Its S3 upload is blocked: there is no checkpoint token in this runtime, as recorded there.

## Limits stated in advance

- Small primes only (p < 563). No asymptotic density is claimed.
- The decision rests on the LRZ/Meagher criterion as used by the reference, and on the analytic-to-algebraic identity checked there.
- No isogeny is computed, and no quartic model is built.
- Even a coverage of three quarters gives exponent 1 only where the transfer step P2 can be completed (`COVERAGE.md` §5). This study does not touch that step.
