# Protocol 016: multiplication-algebra rank drop with quotient lift

Protocol ID: `PRIMEFIELD-IC-MULTIPLICATION-RANKDROP-QUOTIENT-016`

Frozen: 2026-11-30, before implementation, candidate execution, target
scoring, or solver timing. Status: `[pcc:unverified]`.

## Question

Can the four-factor-base-zero condition for a target-normalized `L(5O)`
section be located through a structured multiplication-matrix corank condition
without enumerating `P^3(F_p)`, four-subsets, triples, or factor-base pairs?
The concrete candidate replaces Protocol 006's high-degree remainder equations
by a sparse quotient-lift system of total degree at most three. It must beat the
matched remainder presentation as a complete solver, not merely restate the
same zero locus.

## Literature and repository closure

The research KB was unavailable: `scripts/research-kb status` returned
`research-kb: no executable found`. The fallback review checked:

- Faugere, Safey El Din, and Spaenlehauer, *On the Complexity of the
  Generalized MinRank Problem*, <https://arxiv.org/abs/1112.4411>. Polynomial
  matrix rank-drop loci and determinantal/Incidence Groebner formulations are
  prior art; a matrix reformulation is not itself a new algorithm.
- Gungah, Alsubaie, and Jaimoukha, *On the Two-parameter Matrix Pencil
  Problem*, <https://arxiv.org/abs/2406.17879>. Multiparameter pencils can be
  inflated to Kronecker systems, but their proved two-parameter rank-one-loss
  setting does not cover this four-parameter corank-four finite-field pencil.
- Burity, Simis, and Tohaneanu, *On the Jacobian ideal of central
  arrangements*, <https://arxiv.org/abs/2101.02735>, and Denham--Steiner,
  *Geometry of logarithmic derivations of hyperplane arrangements*,
  <https://arxiv.org/abs/2112.13462>. Products of arrangement linear forms,
  their singular/Jacobian loci, and pair ideals are established objects.
- Semaev, *Summation polynomials and the discrete logarithm problem on
  elliptic curves*, <https://eprint.iacr.org/2004/031>. Resultant-defined
  elliptic decomposition equations are the primary comparison boundary.
- Repository Protocol 006
  `research/primefield_ic_elliptic_normal_remainder_ideal_20261130/PROTOCOL.md`,
  Protocol 015
  `research/primefield_ic_elliptic_normal_cremona_pair_code_20261130/RESULT.md`,
  and `research/decomposition_leads_a1_a10_20261128/A10_WORKSTREAM.md`.
  Protocol 006 already solves the exact remainder ideal, Protocol 015 shows a
  pair-code representation remains pair dominated, and A10 requires a
  structural parameter rather than syntax-only MinRank lifting.

No checked source was found applying the exact rational factor-base
multiplication pencil and quotient-lift presentation below. That search gap is
not a novelty or priority proof.

## Exact algebraic bridge

For `E: y^2=x^3+a*x+b`, let `n | p-1` and require `p` not divide `2n`.
Let `V` be the roots `zeta in mu_n(F_p)` for which the curve fiber consists
of two distinct rational points, and put

```text
g_FB(x) = product_(zeta in V) (x-zeta),
R_FB = F_p[x,y] / (g_FB(x), y^2-(x^3+a*x+b)).
```

The frozen panels are separable but not all fully split: `p=31,n=10` has nine
rational root fibers. In the basis
`(1,x,...,x^(|V|-1), y,xy,...,x^(|V|-1)y)`, multiplication by
`F=A(x)+B(x)y` is the `2|V|` square structured pencil

```text
M_F = [ M_A       M_(B*f) ]
      [ M_B       M_A     ],       f=x^3+a*x+b,
```

where every block is polynomial multiplication modulo `g_FB`; it is cyclic
convolution exactly when `g_FB=x^n-1`. Chinese remaindering and the two
rational square roots diagonalize `M_F` to the values `F(P)` at the `2|V|`
factor-base points. Therefore

```text
nullity(M_F) = #{P in factor base : F(P)=0}.
```

This identity is an obligation to verify, not an assumed speedup.

For target `T=(r,s)`, use the Protocol 006 affine chart

```text
A=a2*x^2+a1*x+a0,  B=x+b0,
a0=s*(r+b0)-a1*r-a2*r^2.
```

Then `F(-T)=0`. With `N=A^2-f*B^2`, exact division defines the monic quartic

```text
q_F = -N/(x-r).
```

Four distinct factor-base zeros imply `q_F | x^n-1`. Conversely, exact
divisibility supplies four distinct roots in `mu_n`; a nonsplit fiber cannot be
a simple norm root over `F_p` (a norm zero there forces both section
coefficients to vanish and hence a repeated root), while `x^n-1` is squarefree.
Direct factor-base recovery and group replay remain mandatory. Thus this is
the Protocol 006 remainder zero locus at the accepted outputs; the only
candidate difference is the solver presentation below.

## Frozen quotient-lift candidate

Introduce a monic unknown

```text
h=x^(n-4)+h_(n-5)*x^(n-5)+...+h_0
```

and solve every coefficient of

```text
q_F*h = x^n-1.
```

The equations are linear in the `h_i`, quadratic in `(a1,a2,b0)`, and total
degree at most three. Compute a lexicographic Groebner basis with all `h_i`
before `a1 > a2 > b0`, extract staged univariate eliminants in
`b0`, then `a2`, then `a1`, and scan each univariate over the complete field.
For every recovered coefficient triple, recompute `q_F`, divide `x^n-1`
exactly, evaluate the original multiplication pencil, recover all factor-base
zeros, and replay the elliptic sum.

The candidate may not enumerate projective coefficient triples, root
quartics, triples, four-subsets, or pairs. A missing eliminant, timeout,
memory limit, or solver exception is retained as `INCOMPLETE`, not converted
to mathematical failure.

## Frozen cells and seeds

Reuse the twelve Protocol 006 legacy cells exactly:

```text
(p,a,b)=(31,5,10),(61,6,29),(101,8,15)
n=5,10; arm=fresh,planted.
```

The `n=5` cells are the declared development panel and `n=10` cells are the
held-out size panel. Targets, planted IDs, factor-base ordering, and target
seeds come byte-for-byte from Protocol 004/006. `SEEDS.json` freezes every new
random stream; no failed or slow cell may be replaced.

## Controls and complete measurements

For every cell retain:

1. Protocol 006 remainder-equation degrees/terms, basis degrees/terms,
   eliminants, root evaluations, result and status under the same process
   limit. The already-running historical Protocol 006 process is evidence
   only for its frozen protocol and is not restarted or fitted here.
2. Direct generic four-point ground truth through the existing 2+2 pair
   control, including exact witness hash and replay.
3. Rational-factor-base multiplication-matrix construction counts, its
   `g_FB` coefficients, matrix dimension/nonzeros,
   direct finite-field ranks, factor-base zero counts, DFT `2x2` block ranks,
   and remainder truth for every recovered section and 32 frozen random
   projective sections per cell.
4. A matched dense-support random quartic map: replace each of the four
   non-leading `q_F` coefficients by a seeded dense quadratic in
   `(a1,a2,b0)` and run the identical quotient-lift solver. Random solutions
   are algebraic controls, not curve witnesses.
5. Protocol 015's exact result digest and direct-pair cost as a binding
   predecessor control. A coordinate re-expression cannot claim the pair
   improvement already rejected there.

Report setup, equation construction, Groebner construction, elimination/root
recovery, candidate verification, factor-base recovery, and exact group replay
separately. Retain wall time and peak RSS as diagnostics. Count generated
equations, variables, input monomials, basis polynomials/monomials/max degree,
root evaluations, recovered triples, matrix entries/rank operations, candidate
sections, and output witnesses. No speed or exponent claim may use wall time
alone or omit failed cells.

Each solver process has a frozen 900-second wall limit, one thread, and a
4-GiB process RSS limit. The preferred execution backend is EKS Spot under
repository policy. Failure to obtain that backend is a recorded execution
blocker, not permission to alter cells or limits.

## Custody and independent verification

- Freeze protocol, seed manifest, producer, verifier, Lean source, commands,
  dependency versions, and source hashes before the first qualified run.
- Run two fresh qualified invocations and require byte-identical canonical
  scientific JSON; timing/RSS lives in separate receipts.
- The verifier must not import the producer. It reconstructs the factor base,
  target, `q_F`, quotient product, multiplication matrix, rank/nullity, direct
  witness set, decision, and predecessor digests.
- Reject at least these mutations: curve coefficient, target sign, one matrix
  block entry, one `q_F` coefficient, one quotient coefficient, eliminant
  degree, witness hash, random-control coefficient, predecessor digest,
  operation count, and decision.
- Retain all nonqualifying trials and explain every post-freeze repair before
  any replacement execution.

## Lean obligations

The pinned Lean file must prove, over an abstract field where appropriate:

1. the block multiplication identity for `(A+B*y)*(U+V*y)` modulo
   `y^2=f`;
2. a diagonal coordinate with nonzero evaluator value contributes no kernel
   coordinate, while a zero evaluator value is unconstrained;
3. under an explicit evaluation-algebra linear equivalence, the kernel of
   multiplication corresponds to functions supported on section zeros;
4. `q*h=x^n-1` implies zero remainder, and conversely exact divisibility by a
   monic `q` supplies the quotient; and
5. the target normalization gives `F(-T)=0` and the norm has factor `x-r`.

The proof does not certify the CRT preconditions or `g_FB` construction for
the empirical curves, the Python implementation, solver completeness,
timings, or an ECDLP complexity claim. No `sorry` or `admit` is allowed.

## Frozen decisions

- `RANKDROP_QUOTIENT_LIFT_ADVANCE`: all twelve cells finish, recover the exact
  direct witness sets, pass every control, and the quotient-lift has strictly
  lower complete symbolic construction plus recovery work than the matched
  remainder solver in every held-out cell without pair materialization.
- `RANKDROP_EQUIVALENT_PRESENTATION_ONLY`: exactness and controls pass, but the
  quotient lift merely matches or exceeds the remainder solver, expands to
  equivalent eliminants/minors, or cannot supply a complete lower cost.
- `RANKDROP_QUOTIENT_LIFT_INCOMPLETE`: at least one qualified cell reaches its
  frozen resource limit or lacks the required staged eliminant, while all
  completed outputs remain exact.
- `INVALID_EXPERIMENT`: any custody, A/A, algebraic identity, exact replay,
  verifier, mutation, or source-binding failure.

This protocol tests a bounded solver presentation. It makes no novelty,
subquadratic, subexponential, scalar-recovery, or complete-ECDLP claim.

