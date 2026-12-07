# Protocol 018: frozen fraction-free Schur charts

Protocol ID: `PRIMEFIELD-IC-FRACTION-FREE-SCHUR-018`

Frozen: 2026-11-30, before implementation, symbolic construction, target
scoring, solver execution, or timing. Status: `[pcc:unverified]`.

## Question and evidence boundary

Can a fixed family of target-independent rank charts turn Protocol 016's
exact rational-factor-base multiplication pencil into a smaller complete
finite-field solve? The candidate replaces the full corank-four determinantal
ideal by sixteen fraction-free Schur numerator equations on each of sixteen
frozen open charts. It must recover the complete direct witness set without
enumerating coefficient triples, factor-base pairs, four-subsets, or roots of
`x^n-1`.

Schur complements, adjugates, bordered minors, fraction-free elimination,
determinantal ideals, MinRank formulations, and summation-polynomial solving
are prior art. This protocol tests one application and makes no novelty or
priority claim for those tools. It also makes no scalar-recovery,
subexponential, or complete-ECDLP claim.

## Literature and repository closure

The research-KB wrapper was unavailable: its status and search calls returned
`research-kb: no executable found`. The fallback review checked:

- Faugere, Safey El Din, and Spaenlehauer, *On the Complexity of the
  Generalized MinRank Problem*, <https://arxiv.org/abs/1112.4411>;
- Bareiss, *Sylvester's Identity and Multistep Integer-Preserving Gaussian
  Elimination*, <https://doi.org/10.1090/S0025-5718-1968-0226829-0>;
- Faugere, Levy-dit-Vehel, and Perret, *Cryptanalysis of MinRank*,
  <https://doi.org/10.1007/978-3-540-85174-5_16>;
- Semaev, *Summation polynomials and the discrete logarithm problem on
  elliptic curves*, <https://eprint.iacr.org/2004/031>;
- McGuire and Mueller, *Some Results on Generalized Semaev Summation
  Polynomials*, <https://eprint.iacr.org/2017/1262>;
- Protocol 016's exact multiplication pencil, A10's exact MinRank boundary,
  and the repository's earlier RR9 Grassmann graph-chart experiment.

No checked source was found testing the exact chart family and curve-derived
pencil below. That bounded search gap is not evidence of novelty.

## Exact algebra

Reuse Protocol 016 byte-for-byte through construction of its multiplication
matrix. For a frozen cell let `v` be the number of rational split root fibers,
`d=2v`, and

```text
M(t) = M0 + a1*M1 + a2*M2 + b0*M3,   t=(a1,a2,b0).
```

The target-normalized constant `a0` is affine in `t`, so every matrix entry is
affine. Protocol 016's independently checked CRT bridge gives

```text
nullity M(t) = #{factor-base points P : F_t(P)=0}.
```

Four distinct zeros therefore require rank `r=d-4`. Before any solver result
is accepted, direct ground truth must confirm that every admissible witness in
the frozen panels has nullity exactly four. A direct witness of larger
nullity makes this experiment `INVALID_EXPERIMENT`; it may not be discarded or
silently assigned to another rank stratum.

For an invertible left/right preconditioner pair `(P_i,Q_i)`, form

```text
N_i(t) = P_i M(t) Q_i = [ A  B ],
                         [ C  D ]
```

where `A` is the leading `r by r` block and `D` is `4 by 4`. On the open chart
`det(A) != 0`, block elimination gives

```text
rank N_i = r + rank(D-C*A^-1*B).
```

Thus rank `M(t)=r` on that chart if and only if all sixteen entries of

```text
E_i(t) = det(A)*D - C*adj(A)*B
```

vanish. Entry `(j,k)` is also the determinant of the `(r+1) by (r+1)` matrix
obtained by bordering `A` with column `B[:,k]`, row `C[j,:]`, and scalar
`D[j,k]`. The producer must derive every numerator both by fraction-free block
construction and by the bordered-determinant identity and require equality.

## Frozen chart family

There are exactly `K=16` candidate charts per `(p,d)`. Chart generation uses
only `(protocol ID,p,d,chart index,side)` and cannot read the curve
coefficients, target, arm, witness set, matrix entries, prior solve output, or
timing.

For each side and chart, HMAC streams generate a permutation matrix `Pi`, a
unit lower-triangular matrix `L`, and a unit upper-triangular matrix `U` over
`F_p`. Set `P_i=Pi*L*U` on the left and `Q_i=Pi*L*U` from the disjoint right
stream. Fisher--Yates permutation choices are the unsigned HMAC word modulo
the current prefix length. Strict-triangle entries are HMAC words reduced
modulo `p`; zero is allowed. Unit diagonals make every matrix invertible
without data-dependent retries.

All sixteen charts are constructed and attempted in index order for every
candidate and random-control cell. Finding a witness does not permit early
stopping. A witness is covered when at least one frozen chart has nonzero
`det(A)` at its exact parameter triple. Any uncovered direct witness makes the
candidate `SCHUR_CHART_INCOMPLETE`; chart replacement or refitting is
forbidden.

## Candidate solver

For each chart construct the sixteen exact polynomials `E_i=0` over `F_p`.
Introduce one inverse variable `u` and add

```text
u*det(A)-1 = 0,
a1^p-a1 = a2^p-a2 = b0^p-b0 = 0.
```

The field equations make the requested solution set explicitly finite; the
inverse equation removes the closed complement of the chart. Compute a
lexicographic Groebner basis in variable order `u > a1 > a2 > b0`. Extract
staged univariate eliminants in `b0`, then `a2`, then `a1`, scan every field
element for each univariate, recover `u`, and re-evaluate every original
equation. A missing eliminant, positive-dimensional basis, exception,
timeout, or memory limit is `INCOMPLETE`, never mathematical failure.

Union and deduplicate triples from all sixteen charts. Reconstruct the
unpreconditioned multiplication matrix, require rank `d-4`, recover its exact
factor-base zero IDs, require four distinct `x` coordinates, compare with the
direct 2+2 ground-truth set, and replay the elliptic sum. Chart solutions that
fail any original condition are retained as rejected algebraic candidates.

The candidate may not enumerate `F_p^3`, coefficient projective space,
factor-base pairs, triples, four-subsets, or roots of `x^n-1`. Enumeration is
allowed only in the separately labelled toy oracle below and in the inherited
direct 2+2 control; its work is never credited to the candidate.

## Frozen cells

Reuse Protocol 006/016's twelve cells, ordering, targets, and planted IDs:

```text
(p,a,b)=(31,5,10),(61,6,29),(101,8,15)
n=5,10; arm=fresh,planted.
```

The six `n=5` cells are the development panel. The six `n=10` cells are the
held-out size panel. No failed, slow, uncovered, or singular cell may be
replaced. `SEEDS.json` freezes every new stream before implementation.

## Controls

### Exhaustive toy coverage

Construct two curve-free affine pencils from frozen streams:

```text
toy-p7-d6-nullity4:   p=7,  d=6, r=2
toy-p11-d8-nullity4:  p=11, d=8, r=4.
```

For each toy, generate dense `M1,M2,M3`, a planted `t*`, and a rank-`r`
matrix `R=X*Y`; retry only `X,Y` under the frozen retry suffix until both have
rank `r`. Set `M0=R-t1*M1-t2*M2-t3*M3`. Exhaustively enumerate all `p^3`
triples, compute exact ranks, and compare the rank-`r` set with the union of
the sixteen chart predicates. The planted point must be in both sets, every
chart predicate must satisfy `det(A)!=0`, and there may be no false positive
or missed rank-`r` point. This is a chart/solver control, not candidate work.

Also test the canonical `diag(I_r,0_4)` matrix with an identity valid chart
and a forced singular chart whose pivot block includes one null coordinate.
The first must accept; the second must refuse even if its numerator equations
vanish. Forced control charts are never added to the candidate family.

### Matched random affine pencil

For each real cell expand the four coefficient matrices of `M(t)`. Retain
their exact dimensions and realized zero/nonzero support masks. Replace every
nonzero coefficient independently by the next nonzero HMAC-derived field
element and leave zero coefficients zero. Apply the same sixteen charts and
identical solver, limits, reconstruction, and accounting. These solutions are
rank-locus controls and are never interpreted as curve witnesses.

### Ground truth and predecessor controls

Retain the direct 2+2 witness hash and replay, Protocol 006 remainder result
and complete work, Protocol 016 quotient result and complete or partial work,
and Protocol 015 pair-code result digest. A predecessor timeout remains a
timeout; no missing work is imputed as zero. The historical Protocol 006
process already in flight remains under its frozen protocol and is not
restarted, duplicated, or fitted for Protocol 018.

Run a byte-identical candidate A/A invocation and a byte-identical random
control A/A invocation. Scientific JSON excludes timing and RSS and must be
byte-identical; runtime receipts are retained separately.

## Complete accounting and limits

For every chart and arm retain:

- source, protocol, seed, input, coefficient-matrix, chart, predecessor, and
  dependency digests;
- matrix dimension and affine support, preconditioner construction field
  operations, and transformed support;
- every Bareiss pivot, swap, polynomial addition, multiplication, exact
  division, degree, monomial count, and maximum live term count;
- `det(A)`, adjugate, bordered-minor, and numerator degrees/terms and both
  construction digests;
- input equations/variables/monomials, Groebner basis size/degrees/terms,
  root evaluations, recovered triples, duplicate triples, and rejected
  triples;
- determinant evaluations, exact ranks/rank operations, chart coverage,
  factor-base recovery, group operations, and witness hashes; and
- exit status, CPU and wall time, peak process-tree RSS, and refusal reason.

Exact algebraic work decides comparisons; wall time and RSS are diagnostics.
Setup, chart construction, equation construction, Groebner work, recovery,
verification, factor-base recovery, and group replay are reported separately.
No failed chart or cell may be omitted from an aggregate.

Each chart solve has a 900-second wall limit, one thread, and a 4-GiB
process-tree RSS limit. All sixteen attempts remain required even after one
limit. EKS Spot is the preferred qualified backend under repository policy;
backend unavailability is recorded and does not authorize a changed panel.

## Custody and independent verification

- Freeze protocol and seeds before source. Freeze producer, independent
  verifier, Lean source, commands, dependencies, and source hashes before the
  first qualified run.
- The verifier may share only the canonical JSON schema, not producer modules.
  It reconstructs streams, preconditioners, both numerator constructions,
  toy census, original matrix ranks, factor-base zeros, witness sets, group
  replay, work-count consistency, predecessor bindings, and the decision.
- Run two fresh qualified invocations and require byte-identical canonical
  scientific JSON. Timing/RSS is excluded from that equality and retained in
  separate receipts.
- Reject mutations of: master seed, chart index, one preconditioner entry,
  one affine-matrix coefficient, one Schur numerator coefficient, one
  `det(A)` value, one recovered triple, one witness ID, random-control support,
  operation count, predecessor digest, and decision.
- Retain every nonqualifying run. Any post-freeze repair requires a documented
  source refreeze and a fresh run; earlier output remains evidence.

## Lean obligations

The pinned Lean file must prove without `sorry` or `admit`:

1. left/right multiplication by invertible matrices preserves rank;
2. for a block matrix with invertible `A`, block elimination gives the Schur
   complement rank identity;
3. `det(A)D-C*adj(A)B=0` is equivalent to zero Schur complement when
   `det(A)!=0`;
4. each numerator entry equals its bordered determinant; and
5. a nonzero `r by r` pivot block plus zero Schur complement gives rank
   exactly `r`.

The proof does not certify the curve fixtures, CRT/nullity bridge, Python
implementation, Groebner completeness, chart coverage, timings, or any ECDLP
complexity claim.

## Frozen decisions

- `SCHUR_CHART_ADVANCE`: all twelve cells and all controls finish; the union
  exactly recovers every direct witness; every verifier and mutation passes;
  and candidate complete symbolic construction plus recovery work is strictly
  below Protocol 006 and Protocol 016 in every held-out cell. A timed-out
  predecessor counts as larger only if its retained partial exact-work vector
  already componentwise exceeds the candidate's completed vector.
- `SCHUR_CHART_EXACT_BUT_EXPANDED`: exactness, coverage, controls, custody, and
  verification pass, but the complete candidate work does not meet that
  strict held-out comparison.
- `SCHUR_CHART_INCOMPLETE`: at least one frozen chart or cell times out, exceeds
  memory, lacks a required eliminant, or misses a direct witness, while every
  completed accepted output remains exact.
- `INVALID_EXPERIMENT`: any source/custody/A-A failure, false chart predicate,
  algebraic identity mismatch, accepted mutation, direct-set mismatch,
  witness replay failure, target-dependent chart, omitted work, or other
  semantic error.

These outcomes classify this bounded presentation experiment only.
