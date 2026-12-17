# Elliptic nets, EDS and division polynomials versus summation polynomials

Date: 2026-12-16. OpenCode session `ses_d82e07892ffeNqDKilxH8hLjN5`
(Conductor T-920), PR #8504. Question asked: can elliptic nets, elliptic
divisibility sequences and division polynomials be used in (or in place of)
Semaev's summation polynomials, and does that help the ECDLP? Companion to
the assessment of the elliptic-net `L[1/2]` preprint (PR #8503).
[pcc:unverified]

## 1. Short answer

Yes, they are the same object seen two ways, and the net is the finer one.

- The `m`-th summation polynomial `S_m(x_1, ..., x_m)` vanishes iff some
  choice of signs gives `eps_1 P_1 + ... + eps_m P_m = O` (Semaev 2004).
- The rank-`m` elliptic net on `(P_1, ..., P_m)` at the index
  `eps in {±1}^m` vanishes iff `eps_1 P_1 + ... + eps_m P_m = O` (Stange
  2011, Lemma 3.1 of the preprint). The `2^{m-1}` classes `eps mod ±1`
  therefore cover exactly the zero set of `S_m`, and `S_m` is the product
  (the `y`-free norm) of the net values over those classes, up to a factor
  supported on coincident abscissae. For `m = 3` the product is exactly
  `S_3`, with no extra factor (section 2). For index calculus nothing is gained by the rewriting
  (section 4); the one place where nets add something is the confluent case
  (repeated points), which `S_m` handles only after a separate degeneration
  (section 3). What the `L[1/2]` preprint does with nets is different in kind:
  it never solves `S_m = 0`; it sums the net over the index using its theta
  structure (section 5). [pcc:unverified]

## 2. The identity for m = 3 (checked)

Stange's addition identity in the preprint's normalization,
`W_{u+v} W_{u-v} = (x(R_v) - x(R_u)) W_u^2 W_v^2` with `W_{e_i} = W_{e_i+e_j} = 1`,
applied in the rank-3 net on `(P_1, P_2, P_3)` with `u = (1,1,0)`,
`v = (0,0,1)` and with `u = (1,-1,0)`, `v = (0,0,1)` gives

```
x_3 - x(P_1 + P_2)               = W_(1,1,1)  W_(1,1,-1)          (W_u = W_(1,1,0) = 1)
(x_2 - x_1)^2 (x_3 - x(P_1 - P_2)) = W_(1,-1,1) W_(1,-1,-1)        (W_u = W_(1,-1,0) = x_2 - x_1)
```

and the classical factorization of the third summation polynomial over
`y^2 = x^3 + a x + b`,

```
S_3(x_1,x_2,x_3) = (x_1 - x_2)^2 (x_3 - x(P_1+P_2)) (x_3 - x(P_1-P_2)),
```

so, with no extra factor at all,

```
S_3(x_1,x_2,x_3) = prod_{eps in {±1}^3 / ±1} W_eps(P_1,P_2,P_3).
```

`nets_vs_summation_check.py` (transcript `nets_transcript.txt`) checks the
factorization exactly on 200 random `(P_1, P_2, x_3)` over `F_10007`
(`a = 3`, `b = 7`): zero failures. The net rewriting of each factor is Stange's
identity and needs no numerical check. The general-`m` statement
`S_m = c * prod_{eps mod ±1} W_eps` up to a factor supported on coincident
abscissae follows from the shared zero set, Semaev's absolute irreducibility
of `S_m` and the fact that the product is invariant under every
`y_i -> -y_i - L(x_i)`; whether the factor is trivial for `m >= 4`, as it is
for `m = 3`, was not derived here. [pcc:unverified]

For `m = 4` the script checks the zero-set statement directly:
`S_4 = Res_X(S_3(x_1,x_2,X), S_3(x_3,x_4,X))` vanishes on 200 planted signed
solutions and, on 200 random abscissa tuples, vanishes exactly when some of
the 16 signed sums is `O`: zero discrepancies.

## 3. The confluent case and the rank-1 net (EDS, division polynomials)

- `S_3(x_1, x_1, x_3) = -4 (x_1^3 + a x_1 + b) (x_3 - x([2]P_1))`: the degree
  in `x_3` drops from 2 to 1 and the surviving root is the duplication
  abscissa (checked, 100 random cases). Repeated points are handled by `S_m`
  only through such degenerations, one per multiplicity pattern.
- The net carries multiplicities natively: `W_(2,1)(P_1,P_3) = x(P_1) -
  x(P_1+P_3)` vanishes iff `[2]P_1 + P_3 = O` (checked, 100 random pairs), and
  the rank-1 net is the elliptic divisibility sequence `W_(n) = psi_n(P)`,
  the division polynomial, vanishing iff `[n]P = O` (checked on a point of
  order 9922 over `F_10007`, zeros in `[1, 3r]` exactly at `r, 2r, 3r`).
- This is the same confluent Frobenius–Stickelberger determinant the lab
  recorded in `research/notes/ecdlp-general/fs_wronskian_corrective_20261205/`
  (P1539, Abel–Jacobi evaluation-minor gate): `S_m` is its `y`-eliminated
  norm, the net is the determinant itself with the `sigma`-normalization that
  makes the Somos recurrence hold.

## 4. What this buys for index calculus: nothing new

- **Solving.** The point-decomposition system `S_{m+1}(x_1, ..., x_m, x(T)) = 0`
  with `x_i` in a factor base is what Gaudry/Diem/Joux–Vitse solve by
  Gröbner bases. Replacing it by the determinantal (net) system keeps the
  `y_i` and the curve equations as extra variables; eliminating them returns
  `S_{m+1}`. The degree data that govern the solving degree are unchanged.
  This is the "index calculus via nets is equivalent to Semaev" statement in
  `RESEARCH_ECDLP_STATE_OF_THE_ART.md` §8.4, now with the explicit `m = 3`
  identity behind it.
- **Evaluating.** Nets evaluate `S_m` at given points in `O(m)` field
  operations through the recurrence, instead of expanding a polynomial of
  degree `2^{m-2}` per variable. That helps sieving-style membership tests
  (is this tuple a decomposition?) but the bottleneck of index calculus on
  prime-field curves is not evaluation.
- **EDS residues / statistics.** Already closed negatively in
  `RESEARCH_EDS_RESIDUE.md` and `EXP-NET-001` (information-tight but inert;
  random-oracle-equivalent collisions). Nothing here reopens that.

## 5. What the L[1/2] preprint does instead

The preprint uses the net not as an equation to solve but as a *weight to
sum*: `Omega(v)` of its §3 is a regularized product of net values that is
nonzero exactly on solutions, and the sum of `Omega` over a sphere of digit
vectors is evaluated through the Tate-curve theta expansion of the net
(`W_v = (units)^{quadratic(v)} * Theta(Z_v, t)`) after degenerating the curve
to a node. That theta structure is a property of the `sigma`-normalized net,
not of `S_m`: `S_m` is a product of `2^{m-1}` such thetas, so it has the same
structure with `2^{m-1}`-fold worse degrees and no advantage. If the
summation mechanism is right (open; see PR #8503, ideas I1–I3), the net is
the right object and summation polynomials are the wrong one; if it is wrong,
neither helps beyond the known equivalence. [pcc:unverified]

## 6. Files

- `nets_vs_summation_check.py` — standard-library Python; exact `F_p`
  arithmetic; checks C1 (`m = 3` factorization), C2 (`m = 4` zero set via the
  resultant), C3 (confluent `S_3`, `W_(2,1)`, `psi_n`). About 10 s.
- `nets_transcript.txt` — its output.

## 7. Sources

- I. Semaev, *Summation polynomials and the discrete logarithm problem on
  elliptic curves*, ePrint 2004/031 (KN-LIT-001).
- K. Stange, *Elliptic nets and elliptic curves*, Algebra & Number Theory 5
  (2011), arXiv:0710.1316 (KN-LIT-018 for the Tate-pairing paper).
- K. Lauter, K. Stange, SAC 2008, ePrint 2008/099 (KN-LIT-247).
- K. Zhang, *Elliptic Curve Discrete Logarithms in L[1/2] Time*, Hexagon
  2612.02490v1 (imported in #8444), §3 and §5.
- Lab notes: `research/notes/cm-isogeny/RESEARCH_EDS_RESIDUE.md`,
  `research/notes/ecdlp-general/RESEARCH_ECDLP_STATE_OF_THE_ART.md` §8.4,
  `research/notes/ecdlp-general/fs_wronskian_corrective_20261205/REVIEW.md`,
  `crypto-autoresearcher:experiments/EXP-NET-001/analysis.md` (via research-kb).
