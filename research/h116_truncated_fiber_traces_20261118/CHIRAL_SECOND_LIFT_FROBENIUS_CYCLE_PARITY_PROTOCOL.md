# H116 chiral second-lift Frobenius-cycle parity protocol

Protocol ID: `H116-CHIRAL-SECOND-LIFT-FROBENIUS-CYCLE-PARITY-001`

Filed after the complete first marked-halving layer was measured null and
before evaluating any second-lift cycle-count bit against scalar parity.
[pcc:unverified]

## Related-work and novelty boundary

The affine Galois action on division preimages is standard Kummer/arboreal
structure.  Cerchia--Rouse, *Uniform bounds on the image of the arboreal
Galois representations attached to non-CM elliptic curves*,
<https://arxiv.org/abs/1909.07468>, describes the action on points
`beta_n` satisfying `ell^n beta_n = alpha`.  Liang--Rouse,
*The density of odd order reductions for elliptic curves with a rational
point of order 2*, <https://arxiv.org/abs/1810.10583>, studies the associated
2-adic affine representation.  Factorization patterns of elliptic division
polynomials and their relation to Frobenius are also classical; see Voloch,
*A note on factorisation of division polynomials*,
<https://arxiv.org/abs/math/0606684>.

Targeted repository, arXiv, ePrint, Crossref and journal searches found no
generic prime-field ECDLP scalar-parity decoder from the complete Frobenius
cycle counts of these target-tethered `[4]`-division fibers.  This is a
prior-art screen, not a novelty proof. [pcc:unverified]

## Frozen second-lift observable

For every admitted marked source or dual model

```text
E: y^2 = x^3 + A*x^2 + B*x,       T=(0,0),
```

write the duplication x-coordinate as

```text
x([2]P) = N(x)/D(x),
N(x) = (x^2-B)^2,
D(x) = 4*x*(x^2+A*x+B).
```

Away from the checked denominator locus, `[4]P=T` is equivalent to
`x([2]P)^2=B`.  Therefore the eight x-coordinate pairs of the 16-point fiber
are the roots of the frozen monic polynomial

```text
H(x) = N(x)^2 - B*D(x)^2.          degree 8
```

Factor `H` over `F_p`.  For each irreducible factor `h` of degree `d`, test
whether `x*(x^2+A*x+B)` is a square in `F_p[x]/(h)`:

- if square, the x orbit lifts to two point cycles of length `d`;
- if nonsquare, it lifts to one point cycle of length `2d`.

The rational marked 2-torsion forces the affine mod-4 Frobenius action into a
2-group, so require all point-cycle lengths to lie in `{1,2,4,8,16}` and the
weighted census to be 16.  Record the complete count tuple
`(c1,c2,c4,c8,c16)` for each of the eight ordered source/dual fibers.

Encode each tuple losslessly in little-endian binary widths `(5,4,3,2,1)`.
This gives 15 bits per fiber and 120 ordered Boolean features.  A feature
abstains when its marked quartic is singular.  Test each feature and its
complement separately, giving 240 frozen rules predicting canonical scalar
parity on the 1,520 frozen nonidentity targets.  Pairwise combinations are
outside this gate.

## Frozen controls

Retain every inherited branch, resultant, binary-quartic, genus-one,
marked-isogeny, rational-halving and first-layer Frobenius control.  For every
admitted second-lift model additionally require:

1. `H` is monic of degree eight, squarefree, and coprime to both `D` and the
   curve right-hand side;
2. deterministic distinct/equal-degree factorization reconstructs `H`, and
   every returned factor passes an independent Frobenius irreducibility test;
3. every residue-field Euler character is exactly `+1` or `-1`;
4. factor degrees sum to eight and point-cycle lengths sum to sixteen;
5. for extension degrees `1,2,4,8`, `deg gcd(H,x^(p^m)-x)` agrees with the
   fixed-root count reconstructed from the factor degrees.

Report factor-degree and point-cycle histograms, nonabstaining feature count,
and target-versus-negation distinction count.  Require a 1,520/1,520 planted
scorer and byte-identical deterministic replay.

## Calibration and conditional algorithm

Rank by `(2*M-C)^2/C` when `2*M>C`.  In each of 4,096 deterministic
within-curve parity shuffles, reselect across all 240 rules.  Retain total and
covered exact counts, all controls and per-curve scores.

A total exact feature with a generic proof would give the public binary
recursion

```text
d=k mod 2,
Q'=[2^(-1) mod r](Q-[d]P)=[floor(k/2)]P.
```

The branch construction, degree-eight polynomial arithmetic and fixed-degree
finite-field factorization have polynomial expected cost in `log p`; the
recursion has `O(log r)` calls.  Thus a proved generic rule would be
polynomial-time and therefore subexponential.  A finite exact fit remains
only a candidate.  A null closes only these 120 single-bit/complement rules,
not the complete second-lift representation. [pcc:unverified]
