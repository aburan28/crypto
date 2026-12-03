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

and `σ_2`, the `s_j` and `e_3` are rational functions of `(σ_1,w_0,w_1,e_3)`.

The elimination **is complete** for n = 3: substituting the four-variable invariants into Q_4 and
taking the resultant with the quartic gives a degree-**8** polynomial with 36 terms in
`(σ_1,w_0,w_1)`; its three F_3-components are all degree 8 (`q4_split.sage`). The standard
system's components are degree 9–12. So the invariant equations are somewhat lower-degree, but
the DRL comparison is not yet clean: for a random target with no F_3 decomposition the invariant
system is empty (`GB = [1]`), and the constructed targets that have decompositions gave a
1-dimensional standard system in the sampled cells. A target with both a decomposition and a
0-dimensional standard system was not found in the 8 triples of the small field.

## Field-equation comparison (q = 3, n = 3)

The components of one F_{q^n} equation are positive-dimensional as an F_q ideal; the
0-dimensional system needs the field equations `a_i^q − a_i = 0` (or equivalently the variables
are already F_q-valued). Adding them to both sides for the constructed target `u_R = 2`:

| system | GB elements | GB degrees | F_3 solutions |
|:--|--:|:--|--:|
| standard P_4 in `(a_1,a_2,a_3)` | 10 | ten of degree 3 | 10 (4 nonzero; one invariant orbit) |
| invariant Q_4 in `(σ_1,w_0,w_1)` | **3** | **1, 1, 3** | 3 (1 valid + 2 extraneous) |

So the invariant system is structurally simpler — two linear equations plus one cubic — but it
is **not exact**: two of its three F_3 solutions do not lift to a factor-base triple and must be
removed by the splitting filter. The valid solution is recovered (the single invariant orbit of
the four nonzero standard solutions).

The degree itself is field-equation-dominated at q = 3 (both max degree 3), so this cell measures
GB size and solution exactness, not a large-q DRL. It is a positive signal for the invariant
route, not a proof of a solver win.

Without field equations — the closer analogue of the large-q setting, where `a_i^q − a_i` is not
added explicitly — the same target gives:

| system | dimension | GB elements | max degree |
|:--|--:|--:|--:|
| standard P_4 in `(a_1,a_2,a_3)` | 1 | 11 | 16 |
| invariant Q_4 in `(σ_1,w_0,w_1)` | 1 | **4** | **8** |

Both have the same three F_3 solutions (one valid, two extraneous). So the invariant system halves
the max degree and cuts the GB from 11 to 4 elements at n = 3, at the cost of a splitting filter.
This is the measured positive signal for the invariant route.

A second, independent cell — λ = a²+a, target from the triple (1,1,1), u_R = 1 — reproduces the
pattern exactly: standard GB **11 / max degree 16** against invariant **4 / max degree 8**, with
10 standard F_3 solutions and the same 3 invariant solutions. So the effect is not specific to one
curve or target.

Caveat: this target has `u_R = 2 ∈ F_3`, i.e. the target is itself in the factor base. That is a
special (though valid) decomposition cell. The n = 4 cell with a target outside `F_3` is the
next test; the constructed targets sampled so far at q = 3 often have `u_R ∈ F_3` or a degenerate
standard system.

## Verdict so far

- The standard FHJRV system's degree of regularity is unchanged; the 184-term Q_6 cannot lower it.
- The invariant-coordinate alternative is a different algorithm. Its Q equation is degree 2 (n=3)
  or 8 (n=6) in the invariants; the n=3 split produces degree-8 equations, versus the standard
  system's degree 9–12. With field equations the invariant GB is 3 elements `[1,1,3]` against the
  standard's 10 cubics; without field equations it is 4 elements / max degree 8 against the
  standard's 11 / 16, with the same solutions plus two extraneous. It is a measured positive
  signal, not yet a large-n win.
- The F_9 toy is degenerate (the only valid λ is j = 0), so F_27 is the smallest useful field.

## Next cell

The n = 3 cell is now measured. The next test is n = 4 (q = 3, F_81, Q_5) with the same
field-equation comparison and an exactness count for the extraneous solutions; only if the
valid-to-extraneous ratio and GB size stay favourable is the n = 5/Q_6 build worth doing.
