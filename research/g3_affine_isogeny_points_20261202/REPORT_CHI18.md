# Twist-label census at larger p: native evaluator, independent replay, frozen census

> **Scope correction, 2026-12-04** (`RED_TEAM.md`, `ERRATA.md` E3): coverage figures here refer to prime-order curves with `f` irreducible over `F_p` (about two thirds of prime-order curves; the (5,3) third has no rational `(2,2,2)` kernel); the 18.6% and 75.8% are different populations, so no "lift" is claimed; "a usable kernel exists" means the label function returns +1, whose correctness above `p = 47` rests on the label constant `kappa_p` (see `FOLLOWUPS.md` for the control run since); the twist-only share is 26.4% (no usable kernel) or 25.2% (both kernels twisted), not "about 26% both twisted". `[pcc:unverified]`

Study `research/g3_affine_isogeny_points_20261202`, 2026-12-03. PDF: [`REPORT_CHI18.pdf`](REPORT_CHI18.pdf)
(source [`REPORT_CHI18.typ`](REPORT_CHI18.typ)). Standing of every number: `[pcc:unverified]`.
Protocol frozen before the data: [`native/PROTOCOL_CHI18_CENSUS.md`](native/PROTOCOL_CHI18_CENSUS.md);
hashes of the instrument, inputs and outputs: [`data/census_manifest.json`](data/census_manifest.json).

## Result

For prime-order genus-3 hyperelliptic Jacobians over `F_p` (odd model, `f` monic irreducible septic), each has two
Frobenius-stable affine-type `(2,2,2)` codomains. Each codomain is either a plane-quartic Jacobian over `F_p`
(label `+1`), a twist (`-1`), or degenerate. The frozen census labelled 1000 curves (2000 codomains) at ten primes
`53 <= p <= 97`, 100 curves per prime:

| Quantity | Earlier study, `p <= 47` | This census, `53 <= p <= 97` |
|:--|:--|:--|
| Jacobian fraction `r` of non-degenerate codomains | 803/1556 = 0.516 [0.491, 0.541] | 977/1973 = **0.495 [0.473, 0.517]** |
| Degenerate codomains (`S_L = 0`) | 44 of 1600 (2.75%) | 27 of 2000 (1.35%) |
| Curves with at least one usable kernel | 606/800 = 0.758 [0.727, 0.786] | 736/1000 = **0.736 [0.708, 0.762]** |
| Same, under `kappa = +1` instead of `chi_p(-1)` | not computed | 740/1000 = 0.740 [0.712, 0.766] |
| Two kernels agree (both non-degenerate; independent of `kappa`) | not computed | 493/973 = 0.507 [0.475, 0.538]; independence predicts 0.500 |

Decision rule as frozen: the census is valid (no label lost, every second evaluation equal); the A/A panel
(`seed 20261204`, `p in {53, 59}`, 50 curves each) overlaps the main panel (r 0.462 [0.394, 0.532] against
0.533 [0.484, 0.582]); and the at-least-one interval overlaps `[0.727, 0.786]` while the agreement fraction is
consistent with independent kernels. So **the 75.8% coverage figure is not contradicted at `53 <= p <= 97`**: the
pooled estimate is 0.736. This says a usable kernel exists for about three quarters of curves in this range. It is not
an algorithm, and it does not evaluate the isogeny on points.

Per prime (labels with `kappa_p = chi_p(-1)`):

| p | curves | jac | twist | degenerate | r [Wilson 95%] | at least one usable |
|--:|--:|--:|--:|--:|:--|--:|
| 53 | 100 | 101 | 94 | 5 | 0.518 [0.448, 0.587] | 75 |
| 59 | 100 | 108 | 89 | 3 | 0.548 [0.478, 0.616] | 82 |
| 61 | 100 | 100 | 97 | 3 | 0.508 [0.438, 0.577] | 74 |
| 67 | 100 | 105 | 93 | 2 | 0.530 [0.461, 0.599] | 80 |
| 71 | 100 | 79 | 118 | 3 | 0.401 [0.335, 0.471] | 63 |
| 73 | 100 | 85 | 112 | 3 | 0.431 [0.364, 0.501] | 67 |
| 79 | 100 | 96 | 102 | 2 | 0.485 [0.416, 0.554] | 72 |
| 83 | 100 | 101 | 98 | 1 | 0.508 [0.439, 0.576] | 75 |
| 89 | 100 | 104 | 93 | 3 | 0.528 [0.458, 0.596] | 74 |
| 97 | 100 | 98 | 100 | 2 | 0.495 [0.426, 0.564] | 74 |

![Jacobian fraction by prime](figures/census_r.svg)

`p = 71` and `73` have the lowest point estimates (0.401 and 0.431). No test beyond the frozen rule was run on
this; across ten primes some spread is expected, and the pooled interval is the reported result.

## Instrument and gates (all on the earlier study's recorded rows unless stated)

- **G1** (native values equal recorded values): 1680 of 1680 evaluations equal, none outside `F_p`
  (`data/chi18_g1.log`).
- **G2** (value lies in `F_p`): 1680 of 1680 here; every census row also, with no `none` label.
- **G3** (independent replay): a validator agent wrote its own Rust program, independent of `native/chi18`, with a
  different field construction, fourth-root algorithm and permutation decoding: 1680 of 1680 equal, labels 803/753/44,
  negative controls fail as they must, A/A passes (`validation/CHI18_REPLAY.md`, verdict REPRODUCED).
- **G4** (A/A): the value is invariant under new root choices, `zeta8^3` and another `sigma`: 1680 of 1680.
- **G5** (counting): the native counter reproduces the recorded `nJ` and charpoly on all 800 recorded curves
  (`data/chi18_count_check.log`).
- Census wall time 1410 s on 4 cores; A/A panel 87 s. Toolchain rustc 1.97.0.

## Limits

- **`kappa_p = chi_p(-1)` is an extrapolation.** The earlier study fitted it after the fact on eight primes
  (17 to 47) by a Smith pair-type control that is not ported here, so it is untested above `p = 47`. The at-least-one
  fraction is nearly the same under `kappa = +1` (0.740), and the agreement fraction does not depend on it, but the
  value of `r` itself does.
- The replay does not validate the derivation of the formula, the `kappa` calibration, or the rule that the square
  class decides Jacobian against twist; those are shared with the earlier study. The earlier labels were cross-checked
  against point counts of the explicit quartic only on 311 kernels at `p <= 47`.
- Toy sizes (`p < 100`), one random `t` per curve (the label does not depend on `t` by construction).
- The validator also left a Python re-compare script, `validation/chi18-replay/crosscheck.py`. AGENTS.md forbids Python
  verifiers, so it is not part of the record; the Rust program is.
- No isogeny on points, no quartic model, no exponent or speed claim.

## Next step

The remaining open step toward a usable transfer is evaluating the isogeny on two target classes (P2), which is out of
scope here. Independent of that, the twist-only quarter (both kernels twisted) is about 26%, and no route for it is
known (`OBSTRUCTION.md`).
