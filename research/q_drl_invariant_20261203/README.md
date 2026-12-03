# Q_6 and the degree of regularity: standard system and the invariant alternative (2026-12-03)

**Kind.** first measurement + scope; Sage for the Gröbner bases, no repository solver change.
**Question.** Does the 184-term, degree-8 Q_6 lower a solver's degree of regularity compared with the
4,125-term P_6?

## The standard system cannot change

`Q_{φ,n} = P_{φ,n}/(X_1...X_n)^{2^{n−3}}`. The FHJRV system (their Eq. 4) is
`P_{φ,n+1}(a_1,...,a_n, φ(−R)) = 0` with `a_i ∈ F_q`; on the factor base `a_i ≠ 0`, so
`Q = 0 ⇔ P = 0`. The scalar restriction of the Q form is the same ideal; the degree of regularity
is a property of that ideal, so it is **identical for P and Q**. The Q row is a compact encoding of
P (184 vs 4,125 terms at n = 6, 22.4×), not a different system.

## First measured cell: q = 3, F_27, n = 3

Curve `y² = x(x−1)(x−λ)` over `F_27` with `λ = 2a²+2` (λ and 1−λ squares, generic j), φ from
FHJRV Prop. 10, and a random target `R`. The standard system is `P_{φ,4}(a_1,a_2,a_3,φ(−R))=0`
over `F_27`, scalar-restricted to **3 equations in 3 variables over F_3**.

- Random targets: the ideal is 0-dimensional.
- One cell (`u_R = φ(−R) = 2a²+1`): 21-element Gröbner basis, degrees
  `6,7,7,8,8,8,8,9,9,9,9,9,9,10,10,10,10,10,11,11,12`; **max degree 12**.
- A target constructed from a known decomposition gave a 1-dimensional ideal in the sampled
  cells; the random-target cells are the ones to use.

## The invariant alternative: where the gain would have to come from

Solving in the G4 invariants of the three factor-base points means unknowns `(σ_1, w_0, w_1)`
(3 over F_3), with `Q_{φ,4}(σ_1,σ_2,w_0,w_1; φ(−R)) = 0` giving 3 equations. Q_4 is degree **2**
in the four-variable invariants, against P_4's degree 4 per variable. But the target split needs
the auxiliary `e_3`: the three-variable invariants satisfy

```text
e_3^4 − w_1 e_3^3 + σ_1 e_3^2 − w_0 e_3 + 1 = 0,
```

and `σ_2`, the `s_j` and `e_3` are rational functions of `(σ_1,w_0,w_1,e_3)`. Substituting the
four-variable invariants into Q_4 and eliminating `e_3` raises the degree; the elimination has not
been completed. This is the step that decides whether the invariant system is lower-degree than
the standard system, and it is a symbolic derivation (a quartic elimination at n = 3, and the
analogous higher-degree elimination at n = 5).

## Verdict so far

- The standard FHJRV system's degree of regularity is unchanged; the 184-term Q_6 cannot lower it.
- The invariant-coordinate alternative is a different algorithm. Its Q equation is degree 2 (n=3)
  or 8 (n=6) in the invariants, but the target split/elimination adds degree; no measured gain is
  established.
- The F_9 toy is degenerate (the only valid λ is j = 0), so F_27 is the smallest useful field.

## Next cell

Complete the n = 3 split (eliminate `e_3` from Q_4) and measure the 3-variable invariant system's
Gröbner basis against the max-degree-12 baseline above. Only if that is strictly lower is the
n = 5/Q_6 build worth doing; otherwise the invariant route is closed with the same evidence.
