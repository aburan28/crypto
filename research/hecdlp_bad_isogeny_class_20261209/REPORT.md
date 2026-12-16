# Report: bad genus-2 isogeny classes are the split ones

![Split rates](figures/split_classes.svg)

*Figure. Fraction of odd-quintic models whose Weil polynomial splits as
`E1 × E2`. Blue: exhaustive `p=5,7,11,13`. Orange: sampled arm A,
2000 curves, `p=17..31`. Source: `receipts/census.json`. `[pcc:unverified]`.*

## Lead

The latest HECDLP isogeny work in this repository is genus-3 affine
`(2,2,2)` **P2** (evaluate `Φ` on target classes as divisors on a plane
quartic). That lane is already open. Prime-order genus-3 Jacobians
**cannot** be `F_p`-split (O1). So a “bad isogeny class” in the Honda–Tate
sense is a **genus-2** question: the class of `Jac(C)` is bad when the
abelian surface is `F_p`-isogenous to a product of elliptic curves.

Walking the class cannot create or destroy that property. Smith’s square
conditions (tractable kernel vs `full_success`) are the opposite: they
are **not** class invariants (`research/weak_isogeny_classes_20261013/`,
`problems/smith-kernel-isogeny-class-walk.md`).

## Method

Native Rust, no `crypto_lib`. Exact `#C(F_p)` and `#C(F_{p²})`, Newton
`(t,s)`, disc `t² − 4(s−2p)` a square with Hasse traces. Positive control:
even-sextic `y² = x⁶ + A x⁴ + B x² + C` with quotients
`E1: Y² = X³ + A X² + B X + C` and
`E2: Y² = C X³ + B X² + A X + 1`. Seeds frozen in `seeds.json` before the
run. Protocol: `PROTOCOL.md`.

## Findings `[pcc:unverified]`

1. **H1.** Every smooth even-sextic at `p=5..31` is split, with traces
   matching the two elliptic quotients and `#J = #E1 #E2`. Zero mismatches.
2. **H2.** On exhaustive odd quintics at `p=5,7,11,13`, the split bit is
   constant on every `(t,s)` class. Zero mixed classes.
3. **Bad classes exist and are common at toy `p`.** At `p=13`, `74997` of
   `342732` squarefree odd quintics (`0.219`) lie in a split class;
   `70` of `364` occurring L-polynomials are split.
4. **Explicit witnesses.** At `p=13`, `27` of those `70` split classes
   also contain an even-sextic model (shared `(t,s)`). Those are odd
   hyperelliptic curves whose class is exhibited as `E1 × E2` by a
   concrete `(2,2)` family member. The other `43` split quintic classes
   have no even-sextic in the exhaustive box.
5. **A/A.** Independent 2000-curve arms at `p=17..31` differ by at most
   `0.0155` in split rate (limit `0.05`). Holdout `p=31` `n=200` is
   `0.190`, unused for tuning.
6. Replay: second process, `census.json` byte-identical.

PDF: `REPORT.pdf` (two pages, generated from the same receipt).

## Limits

Toy primes. Classification, not a solver. No genus-3 split, no P2
evaluation, no Jac-versus-rho ranking, no `PCC-*` claim (no
coordinate-input evaluator). The Smith g=3 hyperelliptic walk stays open.

## Sources checked (KB)

KB unavailable in this runtime. Repository fallback listed in
`PROTOCOL.md` and `README.md`.

[pcc:unverified]
