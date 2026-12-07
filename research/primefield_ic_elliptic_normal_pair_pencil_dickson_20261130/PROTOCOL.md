# Protocol 014: pair-pencil Dickson-gcd locator

Frozen: 2026-11-30, after merged Protocol 013 result PR #6067 and before
implementation or pair-pencil output. All claims remain `[pcc:unverified]`.

Protocol ID: `PRIMEFIELD-IC-ELLIPTIC-NORMAL-PAIR-PENCIL-DICKSON-014`

## Question

Can the exact Protocol-013 residual construction be batched one dimension
earlier? Instead of enumerating every signed triple, fix two distinct-label
factor-base points. Their corrected rows cut target-normalized section space
to a projective pencil. Derive all pencil parameters whose two residual
intersection abscissas lie in the root-of-unity factor base by one univariate
gcd, without enumerating `p+1` parameters or every third base point.

## Candidate algebra

For each independent corrected-row pair, compute a deterministic kernel basis
`theta_0,theta_1` and the complete pencil
`theta(t)=theta_0+t*theta_1`, plus `theta(infinity)=theta_1`.
For each section form

```text
N_t(X) = A_t(X)^2 - (X^3+a*X+b)*B_t(X)^2.
```

The selected abscissas `x_i,x_j` and target abscissa `r` are known roots.
Perform exact symbolic division by
`(X-r)(X-x_i)(X-x_j)`, leaving

```text
q_t(X) = L(t)*X^2 + M(t)*X + K(t),
```

where `L,M,K` have degree at most two in `t`. For `L(t) != 0`, write the
monic residual quadratic as `X^2-S(t)X+P(t)` with
`S=-M/L`, `P=K/L`.

If its roots are `alpha,beta`, both lie in `mu_n` exactly when

```text
P(t)^n = 1,
D_n(S(t),P(t)) = 2,
```

where `D_0=2`, `D_1=S`, and
`D_k=S*D_(k-1)-P*D_(k-2)`. Clear denominators without division:

```text
F_n(t) = K(t)^n - L(t)^n,
R_0(t) = 2,
R_1(t) = -M(t),
R_k(t) = -M(t)*R_(k-1)(t) - K(t)*L(t)*R_(k-2)(t),
G_n(t) = R_n(t) - 2*L(t)^n.
```

Compute the monic gcd of `F_n,G_n`, enumerate only its rational roots, and
process the infinity chart separately. At each root reconstruct `q_t`, solve
the quadratic over `F_p`, recover section-determined ordinates, require two
new distinct factor-base labels, and replay the exact four-point sum. Reject
`L=0`, repeated-root, denominator, off-curve, base-membership, and group-sum
failures explicitly. No scan over all `t`, all third points, or `F_p` is
allowed in the candidate arm.

The equivalence uses odd characteristic: if
`z=alpha^n,w=beta^n`, then `zw=1` and `z+w=2` imply
`(U-1)^2=U^2-2U+1`, hence `z=w=1` over the algebraic closure.

## Closure boundary

Retain Semaev point decomposition, Diem plane-curve/Riemann--Roch index
calculus, Fisher elliptic-normal-quintic geometry, Protocol 004's
root-of-unity quotient test, Protocols 011/012's section pencil, and Protocol
013's residual completion. Dickson/Newton recurrences and polynomial gcds are
classical. The exact frozen composition is a new experiment in this chain,
not a novelty or priority claim.

## Frozen panel and controls

Reuse exactly the 22 Protocol-013 cells, targets, bases, and ordering. No
fixture or exception may be replaced.

1. **Direct pencil enumeration:** enumerate all `p+1` projective parameters
   for each pair and run the identical residual-quadratic recovery. Its exact
   witness set is the candidate correctness oracle, not a cost target.
2. **Residual quintic:** independently reconstruct Protocol 013's triple
   completion and exact cost counts.
3. **Generic pair-sum:** reconstruct direct four-subset truth and the generic
   pair table.
4. **Wrong orientation:** run the full symbolic pencil/gcd pipeline with the
   Protocol-011 row and its ordinate sign; report exact target replays without
   fitting.
5. **Synthetic quadratic controls:** deterministically supply split quadratic
   pencils with known `mu_n` roots, nonsplit quadratics, a repeated root, an
   `L=0` chart, and an infinity-only solution. Require exact classification.

## Measurements

Record pair pencils, dependent pairs, symbolic division remainders, degrees
and dense coefficient sizes of `L,M,K,F_n,G_n,gcd`, polynomial additions,
multiplications, inversions, gcd divisions, rational-root work, infinity
charts, recovered quadratics, residual roots, base probes, replay trials,
hits, duplicates, and witness hashes. Separately retain direct pencil
parameter visits, Protocol-013 triples and field operations, and generic pair
additions. Wall time is diagnostic only.

Run twice and require byte identity. A separately structured verifier must
rebuild direct four-subset truth, all symbolic polynomials and controls, and
reject mutations to target, kernel basis, one coefficient in each of
`L/F_n/G_n/gcd`, a recovered parameter, witness hash, infinity control,
operation count, and decision.

## Lean obligations

Lean must prove the quadratic-root recurrence, the homogeneous recurrence
relation `R_k=L^k*D_k`, and the implication from product-one plus trace-two to
both nth powers being one in odd characteristic. It does not formalize the
finite polynomial implementation, empirical sets, or complexity.

## Frozen decision

Any custody, exact-set, direct-pencil, residual, generic-pair, synthetic,
A/A, verifier, mutation, or Lean failure gives `INVALID_EXPERIMENT`.

If all candidate sets are exact and every OOS cell tests fewer gcd-root
parameters than both direct pencil visits and Protocol-013 rank-three triples:

- return `PAIR_PENCIL_COMPONENT_ADVANCE` only if total charged candidate
  field operations are also below Protocol 013 in every OOS cell;
- otherwise return `PAIR_PENCIL_ROOT_COMPRESSION_BUT_OPERATION_DOMINATED`.

All other valid outcomes return `PAIR_PENCIL_NO_COMPONENT_ADVANCE`.

## Claim boundary

Root-set compression is not a runtime or ECDLP speedup. The candidate still
constructs `Theta(B^2)` pair pencils and symbolic polynomials of degree
`Theta(n)`; it may merely move cubic work into polynomial arithmetic. No
subquadratic, subexponential, relation-rank, scalar, or complete ECDLP claim
is authorized.
