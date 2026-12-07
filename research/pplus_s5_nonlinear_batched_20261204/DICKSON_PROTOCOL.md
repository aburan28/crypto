# Protocol v2: ordinary-coordinate Dickson S5 orbit norm

Date: 2026-12-04. Branch:
`codex/pplus-s5-dickson-basis-norm-20261204`. Draft PR: #6825.
Standing: prospective deterministic local experiment; every outcome remains
`[pcc:unverified]`.

## Question

Can the four complete sign children of the target-specialized Prime31 S5 norm
be contracted before Laurent lifting, while retaining the actual Dickson
coordinate required by the next depth?

For

```text
f(x,y,z)=S5(0,x,y,z,1391443431),
```

form `prod f(+/-x,+/-y,z)` by two parity norms in the ordinary variables. The
first result is expressed in `U=x^2,V=y^2`; translate it exactly to the next
Dickson coordinates `X=D_2(x)=x^2-2`, `Y=D_2(y)=y^2-2` by substituting
`U=X+2,V=Y+2`. This is a Dickson-substituted Semaev elimination, not a change
of factor base or an enumerated pair spectrum.

## Frozen public fixture and exclusions

Use `p=2^31-1`, `E: y^2=x^3-3x+21`, fixed S5 coordinate zero, and target
abscissa `1391443431`. Reconstruct the actual degree-at-most-eight S5 tensor by
deterministic interpolation. There is no random seed, S3 oracle, pair tensor,
root grid, object-storage checkpoint, or cross-target cache. Public replay is
not a zero-knowledge proof.

The shared research KB is unavailable; repository fallback search found no
prior ordinary-coordinate parity-before-Laurent implementation. The closest
primary committed predecessor is
`research/pplus_s5_special_resultant_20261202/`, which uses ordinary-field
Graeffe steps in a different `17^4` special-resultant experiment and supplies
the Git-only custody precedent. The v1 Laurent orbit experiment is the direct
comparison.

## Frozen exact component costs

The ordinary S5 tensor has dimensions `9 x 9 x 9`. For dense schoolbook
convolution, the strongest paired baseline descends the first even coordinate
before its second product:

```text
M_paired_norm = 729^2 + (9*17*17)^2 = 7296642.
```

The parity/Graeffe circuit uses

```text
M_fused_norm = (5*9*9)^2 + (4*9*9)^2
             + (9*9*17)^2 + (9*8*17)^2
             = 3663306.
```

Translate both norm outputs with Horner multiplication by `T+2`. Each axis has
561 coefficient lines of degree 16 and uses `1+...+16=136` field products per
line, so the two axes cost exactly

```text
M_translate = 2*561*136 = 152592.
```

The charged totals are therefore 7,449,234 paired products and 3,815,898 fused
products. The prior Laurent fused circuit used 183,633,490 products. These are
preregistered integer counts, not execution evidence; the native producer must
emit them and produce identical paired/fused coefficient tensors.

Process time is a secondary local diagnostic. The primary component metric is
the exact base-field product count. No end-to-end ECDLP or complete-query speed
claim is in scope.

## Correctness and independent replay

The candidate reconstructs S5 with Gaussian determinant elimination, computes
the paired and fused ordinary-coordinate norms, applies both translations, and
requires exact coefficient equality.

The verifier shares no Rust module. It rebuilds S5 by all determinant
permutations, recomputes only the fused Dickson tensor, and checks three fixed
evaluation identities:

```text
input(x,y,z) = S5(0,x,y,z,target),
output(x^2-2,y^2-2,z) = prod input(+/-x,+/-y,z).
```

It binds the public parameters, custody and forbidden-operation fields, exact
dimensions and costs, state/witness stops, and candidate digests. A separately
mutated coefficient-equality field must make the verifier exit nonzero.

## Admission boundary and outcomes

The materialized width recurrence remains

```text
(L_x,L_y,L_z) -> (2*L_x-1,2*L_y-1,4*L_z-3),
```

with asymptotic state factor 16. The scalar norm certifies a nonzero four-child
miss but does not select a zero child. Consequently this experiment cannot
admit `m=7` even if the component comparison wins.

- `DICKSON_BASIS_STATE16_STOP_WITH_COMPONENT_ADVANTAGE`: exact tensors and
  replay agree, the charged fused count is lower than both ordinary paired and
  Laurent fused controls, but state factor 16 or the selector gap remains.
- `INDETERMINATE`: any construction, custody, equality, replay, evaluation,
  mutation, or count obligation remains open.

## Custody and stop rule

The owner's repeated instructions “We don’t have S3 rn” and “Run it locally”
activate the already merged narrow custody mode
`git_only_owner_override_20261202`, as documented in
`GIT_CUSTODY_AMENDMENT_DICKSON.md`. Before the producer starts, the Git custody
gate must bind a clean attached worktree, published branch head, complete
resume record, source hashes, compiler versions and release binary hashes.

One complete candidate/verifier/mutation panel is authorized. Preserve its
outputs unchanged, commit and push them before any scientific follow-up.
