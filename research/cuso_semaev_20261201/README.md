# Upstream cuso on Semaev S3 and S4: the recorded closure reproduced (2026-12-01)

**Kind.** external-tool check; no new method, no measurement of recovery. **Card.**
`backlog/XP-20261130-cuso-grbner-shifts` (narrowed to this check). **Tool.**
[github.com/keeganryan/cuso](https://github.com/keeganryan/cuso), cloned 2026-12-01,
installed editable into the local Sage 10.10.rc0 (`sage -pip install -e .`); `fpylll 0.6.4`
came with Sage.

## Result

| polynomial | variables | box | cuso δ* | recorded W10 reach | agrees |
|:--|--:|:--|:--|:--|:--|
| `S_3(x1,x2,z)`, generic `a=3, b=5, z=7` | 2 | `[0,2]^2` | **1/6** | 1/6 | yes |
| `S_4(x1,x2,x3,z)`, built as `Res_U(S_3(x1,x2,U), S_3(x3,z,U))` | 3 | `[0,4]^3` | **1/24** | 1/24 | yes |

Both computed with `cuso.symbolic.get_asymptotic_bounds` (`SymbolicCoppersmithProblem`, the
full box vertices as the monomial set, `precompute_multiplicity = 1`, no t-shifts). S5 was
not run: its asymptotic value 1/80 is already recorded, and the feasible-dimension figure
(1/313) is a determinant computation, not cuso's asymptotic bound.

**Consequence.** The 2026-10-18 desk conclusion — the box is closure-optimal for the
single-polynomial family — holds against the published tool, not only against the local
bound script. Nothing above 1/6 appears, so the Coppersmith slot's closure stands. The
S5 cell and the feasible 1/313 remain as recorded in the study, not retested here.

## Compatibility patch (recorded, not hidden)

cuso's `src/cuso/symbolic/ideal.py` line 72 called `round()` on a Sage `RealNumber`, which
Sage 10.10 no longer supports; the local clone replaces it with
`int(round(float(w * p_weight)))`. The patch is outside this repository (third-party
checkout) and is the only change made to the tool.

## Files and commands

- `cuso_check.sage`: driver (external-tool glue, ~50 lines); `sage cuso_check.sage {s3|s4}`.
- `s3.txt`, `s4.txt`: full output, including the support and total degree printed before the
  bound (`S_3` 9 monomials, total 4; `S_4` 125 monomials, total 12).

## Limits

The driver uses numeric `a, b, z`; the asymptotic bound depends on the polynomial's support,
which is generic for these values. One multiplicity and one shift-set choice (the full box)
per polynomial; cuso's other strategies are not exercised. No root recovery was attempted.
