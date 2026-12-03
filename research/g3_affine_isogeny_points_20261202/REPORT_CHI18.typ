#set document(title: "Twist-label census at larger p")
#set page(paper: "a4", margin: (x: 2cm, y: 2cm), numbering: "1 / 1")
#set text(size: 10pt)
#set par(justify: true)

= Twist-label census at larger $p$: native evaluator, independent replay, frozen census

*Study:* `research/g3_affine_isogeny_points_20261202`. *Date:* 2026-12-03. *Standing:* every number is `[pcc:unverified]`. Protocol frozen before the data (`native/PROTOCOL_CHI18_CENSUS.md`); hashes in `data/census_manifest.json`. Toy sizes, no speed or exponent claim.

== 1. Result

Each prime-order genus-3 hyperelliptic Jacobian over $FF_p$ (odd model, $f$ monic irreducible septic) has two Frobenius-stable affine-type $(2,2,2)$ codomains. Each is a plane-quartic Jacobian over $FF_p$ (label $+1$), a twist ($-1$), or degenerate. The frozen census labelled 1000 curves at ten primes $53 <= p <= 97$, 100 per prime.

#table(
  columns: (30%, 33%, 37%),
  inset: 4pt,
  table.header([*Quantity*], [*Earlier study, $p <= 47$*], [*This census, $53 <= p <= 97$*]),
  [Jacobian fraction $r$], [803/1556 = 0.516 [0.491, 0.541]], [977/1973 = *0.495 [0.473, 0.517]*],
  [Degenerate codomains], [44 of 1600 (2.75%)], [27 of 2000 (1.35%)],
  [Curves with at least one usable kernel], [606/800 = 0.758 [0.727, 0.786]], [736/1000 = *0.736 [0.708, 0.762]*],
  [Same under $kappa = +1$], [not computed], [740/1000 = 0.740 [0.712, 0.766]],
  [Two kernels agree ($kappa$-independent)], [not computed], [493/973 = 0.507 [0.475, 0.538]; independence predicts 0.500],
)

Frozen decision rule: the census is valid (no label lost, every second evaluation equal); the A/A panel ($p in {53, 59}$, 50 curves each, seed 20261204) overlaps the main panel ($r$ = 0.462 [0.394, 0.532] against 0.533 [0.484, 0.582]); and the at-least-one interval overlaps $[0.727, 0.786]$ with agreement consistent with independent kernels. So the 75.8% coverage figure is *not contradicted* at $53 <= p <= 97$: the pooled estimate is 0.736. This says a usable kernel exists for about three quarters of curves in this range. It is not an algorithm and does not evaluate the isogeny on points.

#figure(
  image("figures/census_r.svg", width: 100%),
  caption: [Jacobian fraction $r$ per prime with Wilson 95% intervals, $kappa_p = chi_p (-1)$ (extrapolated above $p = 47$). Grey: earlier rows re-labelled natively; blue: the frozen census. Data: `figures/census_r.data.json`, from `data/chi18_g1.log` and `data/census_analysis.txt`.],
)

#table(
  columns: (auto, auto, auto, auto, auto, 1fr, auto),
  inset: 3pt,
  align: center,
  table.header([$p$], [curves], [jac], [twist], [degen.], [$r$ [Wilson 95%]], [$>=1$ usable]),
  [53], [100], [101], [94], [5], [0.518 [0.448, 0.587]], [75],
  [59], [100], [108], [89], [3], [0.548 [0.478, 0.616]], [82],
  [61], [100], [100], [97], [3], [0.508 [0.438, 0.577]], [74],
  [67], [100], [105], [93], [2], [0.530 [0.461, 0.599]], [80],
  [71], [100], [79], [118], [3], [0.401 [0.335, 0.471]], [63],
  [73], [100], [85], [112], [3], [0.431 [0.364, 0.501]], [67],
  [79], [100], [96], [102], [2], [0.485 [0.416, 0.554]], [72],
  [83], [100], [101], [98], [1], [0.508 [0.439, 0.576]], [75],
  [89], [100], [104], [93], [3], [0.528 [0.458, 0.596]], [74],
  [97], [100], [98], [100], [2], [0.495 [0.426, 0.564]], [74],
)

$p = 71$ and $73$ have the lowest point estimates (0.401, 0.431). No test beyond the frozen rule was run; the pooled interval is the reported result.

== 2. Instrument and gates

- *G1:* native values equal recorded values: 1680 of 1680, none outside $FF_p$. *G2:* the value lies in $FF_p$ on every evaluation and census row. *G4:* invariant under new root choices, $zeta_8^3$ and another $sigma$: 1680 of 1680. *G5:* the native counter reproduces the recorded $\#J$ and charpoly on all 800 recorded curves.
- *G3, independent replay:* a validator agent wrote its own Rust program, independent of `native/chi18`, with a different field construction, fourth-root algorithm and permutation decoding. 1680 of 1680 equal, labels 803/753/44, negative controls fail as they must, A/A passes (`validation/CHI18_REPLAY.md`, verdict REPRODUCED).
- Census wall time 1410 s on 4 cores; A/A panel 87 s. rustc 1.97.0.

== 3. Limits

- $kappa_p = chi_p (-1)$ is an extrapolation: fitted after the fact on eight primes ($17$ to $47$) by a Smith pair-type control that is not ported here, so untested above $p = 47$. The at-least-one fraction barely changes under $kappa = +1$ (0.740) and the agreement fraction does not depend on it, but $r$ does.
- The replay does not validate the formula derivation, the $kappa$ calibration, or the rule that the square class decides Jacobian against twist; these are shared with the earlier study, whose labels were checked against point counts of the explicit quartic only on 311 kernels at $p <= 47$.
- Toy sizes ($p < 100$); one random $t$ per curve. The validator's Python re-compare script (`validation/chi18-replay/crosscheck.py`) is not part of the record, since AGENTS.md forbids Python verifiers.
- No isogeny on points, no quartic model, no exponent or speed claim. The twist-only quarter (about 26% of curves) has no known route (`OBSTRUCTION.md`).
