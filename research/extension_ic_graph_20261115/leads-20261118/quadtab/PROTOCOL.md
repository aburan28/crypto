# quadtab: the quadratic factors of G from an incidence table (frozen protocol)

Lane `quadtab`, 2026-12-03. This protocol is frozen by the commit that adds
`SOURCES.sha256`, before any measured data. Every result will be [pcc:unverified].

## 1. Lead and evidence before the freeze

After divlead (`../divlead/runs/`), relation collection is about 66% of the
post hoc end-to-end counted cost [pcc:unverified]. In the t0000 relations
profile (lasmall configuration), line enumeration cost 403.7e9 bitops, and its
Frobenius step alone 239.6e9: about 1,270 F_p products per B over 153,600 Bs
[pcc:unverified].

For each B, line enumeration factors `G = Im(B²h)` (degree 8 for m = 9) far
enough to list its monic divisors of degree 4. The F_p roots of G already come
from an incidence table (relroots). The rest `z0` (degree `n`) then goes
through `x^p mod z0`, the Frobenius columns, the powers `x^{p^d}`, a gcd per
degree and, when a group must be split, Cantor–Zassenhaus.

A cycle-type model of degree-8 polynomials, with each step's product count,
gives about 1,235 products per B for this Frobenius work, which matches the
profile. If the irreducible quadratic factors were also known, the model
drops to about 821 products: what is left has no factor of degree 1 or 2, so
at degree 3 to 5 it is irreducible with no Frobenius, and at degree 6 to 8 the
Frobenius is taken modulo a smaller polynomial. The gcd for degree 2 and the
splitting of the degree-2 group are saved as well. [pcc:unverified]

The research-kb tool was not reachable from this container
(`scripts/research-kb`: no executable found), so no knowledge-base receipt is
recorded. This protocol makes no novelty claim.

## 2. The change (`build/patch_quadtab.py`, active only with `QUADTAB=1`)

**The table.** For m = 9, `B = x + b0 + b1·t` with `b1 ≠ 0`. A point
`x = x0 + x1·s` of `F_{p²} \ F_p` (`s² = ω`) is a root of G exactly when
`x + b0 = ν·b1` for a root ν of `ν²h1(x) + 2νh0(x) + ωh1(x)`. Because b0 and
b1 lie in F_p, each pair (x, ν) gives one B: `b1 = x1/ν1` and
`b0 = ν0·b1 − x0`.

The table enumerates `x1 = 1 … (p−1)/2` (one point of each conjugate pair) and
every x0. It evaluates h0 and h1 by forward differences in x0, and takes
square roots and inverses from the existing tables (`setup.sqrt`, invtab's
`(2y)⁻¹`). Each quadratic `X² − 2x0·X + (x0² − ωx1²)` is filed under its B.

The table is built once per process, on first use in line enumeration, and
charged then:
- every F_p product and addition goes through `mm`/`am`/`sm`;
- two words per table read, two per stored entry, and two per slot of the
  index.

On t0000 it cost 10.8e6 products, 24.2e6 additions and 8.4e6 words, with
506,985 entries [pcc:unverified]. Each lookup is charged 4 words plus 2 per
entry. If some x is a root of both h0 and h1, no table is built and nothing
changes.

**The factoring** (`FpRing::factor_lazy_quads`, used only when the roots hint
and the table both apply):
- The squarefree check and the root division are unchanged.
- The product of the listed quadratics is the degree-2 distinct-degree group.
  It is divided out with an asserted zero remainder.
- What remains has degree 0, 3, 4 or 5 (irreducible, no Frobenius), or degree
  6 to 8. In that case the Frobenius, the powers and the gcds for d ≥ 3 run
  modulo it.
- The groups, the "need to split" rule and the splitting of the groups of
  degree 3 and above are the original code.
- The degree-2 group, when it must be split, goes through `edf_quads`. It
  draws exactly the random polynomials `edf_frob` draws. For each quadratic q,
  `t = r + r^p mod g` reduces to the constant `Tr(r mod q)`. So t is constant
  exactly when all those traces are equal, and the gcd is the product of the
  q whose trace is a non-zero square. The split, the recursion order and the
  RNG state are therefore those of `edf_frob`.

**Why the outputs should be identical.** The factor list is the same, in the
same order, and the RNG draws are the same, so every line, sieve hit and
relation is the same. Without `QUADTAB=1` the patched binary runs the divlead
code exactly.

`QUADTAB_CHECK=1` (development only, never in the measured run) also runs the
original factoring on a clone of the RNG. It asserts that the factor lists
and the next RNG output agree.

## 3. Design

- **Targets:** the 128 measured targets of l1c1-cost run 1, with the same
  public inputs and collect seeds, checked against run 1's `RAW.sha256`. t0000
  and t0001 were development targets.
- **Arm A:** the divlead binary `divlead_prepare` with
  `RELROOTS=1 FROBSPLIT=1 INVTAB=1 FDSQ=1 LASMALL=1 DIVLEAD=1`. Its hash is
  checked against `../divlead/runs/build.out`.
- **Arm B:** `quadtab_prepare` with the same flags plus `QUADTAB=1`. It is
  built by `build/build.sh`: divlead's build plus `patch_quadtab.py`.
- **Order:** A then B at even positions, and B then A at odd positions. One
  process runs at a time on the local shared host.

## 4. Gates (any failure means STOP; no verdict)

- **IDENTITY (KILL-CORRECTNESS):** on every target, every output file of B
  except `pipeline.summary.json` is byte-identical to A's. B's summary equals
  A's once `phases`, `rank_checks` and the wall field are removed.
- **RANK (KILL-RANK):** on every target, B's `rank_checks` equal A's in full
  once every key ending in `wall_ns` is removed.
- **PC1:** two checks on arm A.
  - A's summary equals run 1's summary once `phases`, `rank_checks` and every
    key ending in `wall_ns` are removed.
  - A's relations, front and descent costs equal the divlead run's committed
    arm B values in `../divlead/runs/results.tsv`.
- **PC0:** on the first 2 targets, the patched binary without `QUADTAB` gives
  outputs and phase costs identical to A's.

## 5. Endpoints and decision rule (`analyze.py`)

Ratios are ratios of sums over targets, with a paired cluster bootstrap 95%
interval (20,000 resamples, seed 20261207).

- **Primary: `R_relations`** = Σ relations(B) / Σ relations(A), in counted
  bitop/v1.
  - MATERIAL-REDUCTION if U < 0.8;
  - else REDUCES if U < 1.0;
  - else INCREASES if L > 1.0;
  - else INCONCLUSIVE.
- **Secondary:**
  - `R_linear_algebra`: expected exactly 1;
  - `R_front`: all phases except descent, B over A;
  - `E2E_with_l1c1_descent`: (front + run 1's counted `C_l1c1`), B over A;
  - `R_relations_vs_frozen_pipeline`: relations of B over the relroots run's arm A;
  - `E2E_vs_original_baseline`: (front_B + `C_l1c1`) over (frozen front + `C_base`);
  - `CPU_prepare_indicative`: user+sys time, B over A. Indicative only.
- **Prediction made before the data**, from t0000 and t0001 (n = 2): an
  `R_relations` of about 0.935 and an `R_front` of about 0.941. The verdict
  comes from the rule, not from this prediction.

## 6. Pre-freeze checks

- **Check mode.** t0000 ran with `QUADTAB_CHECK=1`: the factor lists and the
  RNG states agreed on every B where the table applied, with no assertion
  failure [pcc:unverified].
- **Development runs.** t0000 and t0001 ran with the dev build. Their outputs
  were byte-identical to the divlead run's arm B, and their summaries were
  equal outside the cost fields. Their relations ratios were 0.9301 and 0.9397;
  descent and linear algebra were unchanged [pcc:unverified].
- **Smoke test.** The runner was exercised on t0000 only, from a scratch copy
  with the SOURCES check disabled and the target count set to 1. IDENTITY,
  RANK, PC1 and PC0 passed. The analysis step stopped at its 128-target
  assertion, as expected.

All of this data is discarded, and t0000 and t0001 are remeasured in the
frozen run. Nothing in the lane changed after the smoke test except this
section.

## 7. Commands

```
S1=<l1c1-cost run-1 scratch> SD=<divlead run scratch> S=<empty dir> bash run.sh
```
