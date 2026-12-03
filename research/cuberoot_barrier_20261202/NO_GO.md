# Consolidated no-go: a classical cube-root algorithm for prime-field ECDLP

Date: 2026-12-02. Status: every candidate technique class attempted is closed;
the only surviving r^{1/3} regime is advice. This is branch (B) of the goal.

| class | closure mechanism | evidence |
|---|---|---|
| index calculus, m-fold | budget `T = r^{1/3-1/m}`; chained S_m width ~2.2b regardless of m; direct S4 2.2b; window m>=12 needs T=r^{1/4}=the floor | `BARRIER.md`, Lean `ic_split`/`window`, `chained`+`S4` measurements |
| treewidth encodings | floor `tw >= b/4`; measured >= 1.25b | Lean caps (`barriers_20261201`), census |
| multi-target walk | affine-shift targets collide trivially: `(Q+t1P)-(Q+t2P)=(t1-t2)P`; no absolute anchor | Lean `door2_shift` |
| advice-free tradeoff | table build + walk `>= 2 sqrt(r)` | Lean `advice_amgm`/`advice_bound` |
| k-tree / birthday | prime-order group has no quotient; filter additive only at the random rate | measured (prior campaign) |
| third-order (collinearity) | trilinear degree, but two b-bit products; measured 20/26 lower | `DOORS.md` measurement |
| covers / Prym | transfer negative, budget-independent | prior PRs #3558/#3560/#3561 |
| p-adic / lifting | formal group needs `r | p`; xedni closed by Kiltz–Schoof | `CLOSURES.md` |
| MOV / small characteristic | special curves only, not general prime fields | literature |
| 3-torsion / 3-isogeny | no rational 3-torsion (`3 ∤ r`); ℓ-descent vacuous for `ℓ ∤ r` (CRT independence); a rational degree-3 isogeny is injective on `E(F_p)`, preserves `r` and the relation degree | Lean `torsion3_trivial`, `descent_no_digit`, `injective_of_ker_pow_three`; Sage b=8/12/16 (`TORSION3.md`) |
| theta / trilinear coordinates | per-variable degree is 2 (Möbius-invariant), so a b-bit product remains; total degree is coordinate-dependent (4→6) and the wrong invariant; best-case degree-1 collinearity measured 20/26 | `THETA.md`, symbolic Möbius check, `DOORS.md` measurement, b/4 floor |
| quantum BHT | `r^{1/3}` quantum only; out of scope | literature |
| advice (`r^{2/3}` table) | `r^{1/3}` time *with* advice; not an algorithm | Lean advice lemmas |

**Conclusion.** A classical cube-root *algorithm* for general prime-field curves
must beat `2 sqrt(r)` without precomputation, i.e. must build the absolute
anchor faster than its size and must find relations at a width the b-bit
product floor forbids. Every class fails at one of those two points. `r^{1/3}`
survives only as a time–advice tradeoff (`r^{1/3}` time, `r^{2/3}` advice).

Lean audit: `CubeRootBarrier.lean` and `barriers_20261201/Obstruction.lean`,
axioms `[propext, Classical.choice, Quot.sound]` (and `[propext]` for
`door2_shift`), no `sorryAx`.

All scheduled technique classes are now covered. Remaining branch-(B) step:
consolidate the Lean file `NoGo.lean` (one theorem per class), re-audit, and
write the final public negative report. See `NEXT.md`.
