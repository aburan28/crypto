# Affine degree of regularity of the prime-field split encodings — protocol

Status: frozen before the first data point (commit recorded in `README.md`).
Pinned goal (docs/ACTIVE.md, 2026-12-09): the point-splitting encoding for
prime fields whose degree of regularity equals its first fall degree, and which
minimises it.  Development check in a cloud container; every number is
`[pcc:unverified]`.

## 1. Why this quantity

`research/pdp_split_fp_dreg_fb_scaling_20261212` (PR #8026) established, as
exact computations on the monomial support:

- the split plans have **no leading-form degree of regularity**: the top forms
  of the links vanish on the locus where every summand unknown is zero and the
  auxiliaries are free, so the leading ideal is positive-dimensional and its
  Hilbert function settles at a positive value;
- homogenising the generators does not remove that component (on `h = 0` the
  quotient is `k[u]` for `[2,1]` and `k[u,v]/(u²v²)` for `[2,1,1]`), so a
  plateau of the generator-homogenised Hilbert function mixes the affine length
  with multiplicities at infinity;
- therefore the ranking of plans by *predicted* `d_reg` in
  `research/pdp_split_fp_dreg_20261209` §3b rests on a semi-regularity the
  split systems do not have.

The quantity the goal asks to minimise must therefore be measured on an object
that sees the lower-degree terms.  This study measures the **affine Hilbert
function**

> `HF^a(D) = dim_k ( k[x]_{≤D} / span_k { m·g : g a generator, deg m + deg g ≤ D } )`,

the Hilbert function of the `h`-saturated homogenisation.  For a
zero-dimensional system it is non-decreasing in `D` and bounded by the number
of solutions over the algebraic closure with multiplicity; **the degree from
which it is constant is the affine index of regularity of the degree-bounded
(Macaulay / XL) solver**, which is the degree at which that solver has all the
information the ideal gives.  This is the operational cost exponent of the
relation phase, so it is the quantity to compare across encodings.

## 2. Objects and instrument

- Curve `y² = x³ + 3x + 5` over `F_1009`, toy parameters, the curve of the
  earlier studies.
- Factor base: `|FB|` distinct rational abscissae from a SplitMix64 stream
  seeded `20261213 ^ (|FB| << 8) ^ (instance << 20)`.
- **Two target classes, both measured for every plan:**
  - `planted`: `m` abscissae drawn from the factor base, each lifted to a
    rational point, summed on the curve; `x_R` is the abscissa of the sum.  A
    decomposition exists by construction, so this is the solvable case *and*
    the positive control: the enumerated solution count must be at least one.
  - `random`: a rational abscissa outside the factor base, as in PR #8026.
    With `|FB|^m ≪ p` this normally has no decomposition, so it measures the
    degree at which the solver proves a refusal.
- Systems: `pdp_split_fp::build_split_system_with_membership` for the plans
  `[3]`, `[2,1]` (m = 3) and `[4]`, `[3,1]`, `[2,2]`, `[2,1,1]` (m = 4);
  membership of degree `|FB|` on every summand, auxiliaries free.
- Instrument: `ffd_fp::affine_hilbert_at_degree` (new in this study, with unit
  tests in the same module and a `--self-test` in the driver, which check
  `x² − 1` → `1,2,2,…` and `(x, y⁴)` → `1,2,3,4,4,…`).  Driver:
  `src/bin/pdp_split_affine_dreg.rs`.
- Null: `ffd_fp::null_control`, same monomial support, random coefficients.
- Solution count: independent enumeration over `FB^m` with each auxiliary
  scanned over `F_p` and filtered by the link it closes
  (`count_solutions` in the driver), which does not use the Macaulay routine.

## 3. Decision rules

- **Stabilisation**: `HF^a` equal for `--runs` (default 3) consecutive degrees;
  the first of those degrees is reported as `constant_from`.  A run of equal
  values is reported as *provisional* unless the constant value equals the
  enumerated solution count, which certifies it is the limit for a
  multiplicity-free system; `(x, y⁴)` is in the instrument's tests as the case
  that reads its limit one degree early.
- **Affine index of regularity** of a cell: `constant_from` when certified.
  Plans are ranked by it, lower first, per `|FB|` and target class; a
  difference is reported as the difference in degrees, never as a ratio.
- **Scaling in `|FB|`**: the measured indices are reported per `|FB|`; with
  three or four sizes no fit is claimed.
- A cell stopped by the budget reports `censored` and makes no claim beyond its
  last completed degree.
- The null arms share the support and differ only in coefficients; a difference
  between system and null is reported as a structural difference, and identical
  profiles are reported as the profile depending on the support alone.

## 4. Seeds

Master seed `20261213`.  Factor base and target streams as in §2; null seeds
`20261213 ^ 0xA11E ^ (|FB| << 8) ^ (instance << 20) ^ ((k + 1) << 40)`.  Two
instances per `|FB|`, one null per cell.  Nothing is tuned on the data.

## 5. Pre-flight

Columns are `C(D + n, n)`: for `n = 3` at `D = 20`, 1 771; for `n = 4` at
`D = 16`, 4 845; for `n = 6` at `D = 12`, 18 564.  The m = 4 plans are
therefore run at the small factor-base sizes first, and a cell whose next
degree would exceed a quarter of the budget is censored rather than started.
Enumeration cost is `|FB|^m · p` link evaluations in the worst case
(`|FB| = 6`, m = 4, p = 1009: about 4 · 10⁶ with pruning).

## 6. Amendment A1 (2026-12-13, after the |FB| = 4 probe, before the measured cells)

The `|FB| = 4` probe (`probe_fb4.jsonl`, retained) refutes two statements of
§2–§3 as written:

- **The degree-bounded affine profile is not monotone.** It rises with the
  column count while `D` is below the largest generator degree — the span then
  holds no multiple of that generator at all — and only falls to the limit
  afterwards. For the unsplit `[3]` plan at `|FB| = 4` the profile is
  `1, 4, 10, 20, 32, 44, 54, 60, 63, 64, 64, 64`, sitting at `64 = |FB|^3`,
  the quotient of the membership-only ideal, for three degrees before the
  degree-12 link enters at `D = 12`. The instrument's documentation is
  corrected in the same commit.
- **The stop rule of §3 is unsafe.** A run of `--runs` equal values fires on
  exactly that pre-entry plateau. The measured cells are therefore run with
  the early stop disabled (`--runs 99`), to the Macaulay bound or the budget,
  and a cell is **certified** only where the profile's value equals the
  independently enumerated solution count. Everything else is reported as
  censored, with its last completed degree and the value there.

No decision rule is weakened: certification by the enumerated count was
already §3's requirement, and this amendment removes a stop that could end a
profile before the ideal's own generators had entered.

## 7. Amendment A2 (2026-12-13, after the review of PR #8118, after the data)

The review of head `423ca4e7` showed that the instrument of §2 measures the
**generator-homogenised** ideal, not its `h`-saturation, and the claim is
correct. Under the linear isomorphism `k[x]_{≤D} → k[x,h]_D`, `f ↦ h^D f(x/h)`,
a row `m·g` maps to `h^(D − deg m − deg g)·m·g^h`, so the span of the rows is
exactly `J_D` for `J = (g_1^h, …, g_r^h)`, and the value returned is
`H_{S/J}(D)`. The filtered quantity this protocol named,
`dim R_{≤D}/(I ∩ R_{≤D}) = H_{S/(J:h^∞)}(D)`, is in general strictly smaller.
Checked independently in this container with a Python reimplementation of the
row construction: for `I = (x, xy − 1)`, which is the whole ring and so has
filtered function zero in every degree, the routine returns `1, 2, 2, 2, 2, 2`,
because `J = (x, xy − h²) = (x, h²)`. The case is now a unit test of the module
and of the driver's `--self-test`.

Consequences for this protocol, all adopted:

- **The metric is renamed** to the generator-homogenised Hilbert profile (or
  fixed-generator Macaulay rank profile). Every claim that it ignores the
  component at infinity, or that it is the affine or saturated Hilbert
  function, is withdrawn. The function is renamed with it.
- **The §3 stabilisation rule cannot be met by a system whose homogenised
  generators share a zero on `h = 0`.** The split chains do: at
  `[0:0:0:1:0]` in `(x_1, x_2, x_3, u, h)` every membership top form and both
  link top forms vanish, which is the same locus whose positive-dimensionality
  PR #8026 measured. For such a system `H_{S/J}(D) ≥ length(R/I) + 1` for all
  large `D`, so the certification criterion is permanently unreachable, and a
  censored split cell is **not** evidence of a larger regularity.
- **What the measured degrees describe is the presentation, not the ideal.**
  The review's Lagrange-idempotent argument bounds the true saturated
  regularity by `3(B − 1)` for the unsplit plan and `3(B − 1) + 1` for the
  split plan, that is 6 and 7 at `B = 3`, far below the 16 to 21 measured here.
  The ranking of encodings this study set out to make therefore needs a
  saturation step, `(J : h^∞)` or a Gröbner basis, and is not made by this
  instrument.
- **No raw datum changes.** Every row, log and digest stays as recorded; the
  committed rows keep the JSON key `affine_hilbert`, which names the
  generator-homogenised value.

The decision rules of §3 and §4 are not weakened by this amendment: the
certification requirement stands, and the amendment narrows what a certified
or censored cell is allowed to mean.
