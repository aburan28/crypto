# P-192 quartic-transfer scale protocol — 28 November 2026

## Question and fixed acceptance gate

Run the complete fixed transfer on the retained NIST P-192 kernel-3 construction:

1. independently verify the actual maps and the identity
   `B F = [6]`, including retained exceptional representations;
2. construct a plane-quartic factor base, collect nontrivial principal
   divisor relations and check them in the quartic Jacobian;
3. apply the actual degree-six map `B=f_*`, independently check the resulting
   P-192 relations, and measure yield, rank and cost; and
4. execute sparse linear algebra and compare the fully charged evidence with
   the native P-192 route.

Success for the new relation run requires one deterministic invocation over
exactly the 10,000 affine vertical candidates `x=0,...,9999`, at least 250
non-reference split-fibre relations, one target-Jacobian zero check for every
relation, one independently reconstructed OpenSSL P-192 zero-sum check for
every transported relation, exact agreement of two sparse ranks, all frozen
mutation controls rejecting, and a cost receipt for every executed stage.
The run stops on the first mismatch. It is not extended or filtered after the
result is known.

The relation target is deliberately a reproducible coverage gate, not a
claim that 250 rows solve a 192-bit discrete logarithm. If sparse elimination
finds no dependencies, that zero yield is the result. If the factor base
continues to grow faster than closed rank, the recovery stage is recorded as
unreached rather than replaced by a smaller post-selected base.

## Prior evidence used, not silently rerun

Current `main` already contains broader completed fixed-construction work:

- `composition_verification_20261126` checks the actual differential identity,
  degree bound and source-infinity convention, proving `B F=[6]` on the
  retained smooth models (unsigned separate-arithmetic standing);
- `correspondence_audit_20261124` separately reconstructs both correspondence
  directions and the elliptic norms for `O,G,-G,2G,Q,-2G`, including the
  old-shift exceptional `-2G` case;
- `km_pushforward_20261126` calls `B` from valid rational KM class spaces on
  twelve cases, including infinity multiplicities, repeated supports, special
  Riemann--Roch spaces and the retained affine triple pole;
- `synthesis_costs_20261126` binds five rebuilt construction artifacts byte for
  byte and records the one-CPU construction chain; and
- `closed_rank_20261127` exhausts the already specified fibre, line, conic,
  norm, residual-graph and ramification families. Those completed domains are
  not rerun or presented as new evidence.

The new wrapper replays the three map checkers above from immutable repository
sources and records their current exits and costs. The historical initial
torsion-basis generation, module records and kernel selection remain supplied,
unpriced inputs exactly as disclosed by `synthesis_costs_20261126`.

## Frozen construction and relation algorithm

The input curve is the retained plane quartic
`p192-d7-kernel3-plane-quartic.json`; the map is the retained
`elliptic-backmap-v1/result.json`. The coefficient field is

```
p = 6277101735386680763835789423207666416083908700390324961279
```

and sparse ranks are over the prime P-192 subgroup order

```
r = 6277101735386680763835789423176059013767194773182842284081.
```

For every fixed integer `x` in the frozen range, factor the degree-four
restriction `C(x,Y)`. Add every rational simple point found to the quartic
factor base. A fully split simple fibre gives an effective hyperplane section
`H_x`. The first such fibre `H_0` in enumeration order is the fixed reference;
each later fibre yields the principal relation `H_x-H_0`. The producer must
factor the complete restriction back, construct the actual KM class, and
require that class to be zero. No recorded expected class is accepted in
place of the Jacobian operation.

Every factor-base point is evaluated through the retained rational map,
including its local exceptional chart. Its P-192 image is subgroup-checked,
signed canonically and deduplicated. The transported sparse row is the signed
image of `H_x-H_0`; the producer requires its P-192 sum to be zero.

Sparse Gaussian elimination is deterministic over `F_r`. It reports row rank,
left-nullity, pivot count, maximum intermediate support, column frequency,
singleton/private columns and any dependency witnesses. Every nonzero
dependency witness is multiplied back into the original sparse matrix before
being counted. The producer never materializes a dense
`relations x factor-base` matrix.

## Independent checker and controls

The checker shares JSON parsing only. It uses separate GMP polynomial/series
code and OpenSSL's named `prime192v1` group. It independently:

1. reconstructs every quartic point and complete split-fibre factorization;
2. evaluates every rational map image, including local charts;
3. verifies canonical deduplication and subgroup membership;
4. reconstructs every sparse transported row and checks its P-192 sum;
5. recomputes sparse rank, nullity, private-column counts and dependency
   products; and
6. checks the retained public `[6]` companions.

Frozen controls change one row coefficient, one curve point, one map image,
one `[6]` companion and one dependency coefficient when a dependency exists.
Each applicable mutation must reject. The no-dependency case is itself bound
by rank equal to the number of rows and does not invent a fifth control.

## Cost and comparison accounting

The wrapper records command lines, source/input/binary hashes, compiler and
OpenSSL versions, exit codes, wall/user/system seconds and maximum RSS for:

- producer build and checker build;
- input/factor-base construction;
- target KM setup and all quartic-Jacobian relation checks;
- map evaluation/subgroup checks and row construction;
- sparse elimination and witness verification;
- the complete producer and independent checker; and
- fresh correspondence, composition and callable-pushforward replays.

The existing synthesis construction receipt is quoted as a separate upstream
cost and is not arithmetically added to nested stage clocks. The complete new
path is reported as construction + relation collection + transfer + sparse
linear algebra + verification + recovery. Recovery cost is zero only if an
actual dependency yields a recoverable scalar; otherwise it is explicitly
`not reached`.

The native P-192 comparison is the standard ideal negation-aware Pollard-rho
expectation `sqrt(pi*r/4)` group operations. It is a model, not a measured
wall-clock result. No speedup ratio, complexity-exponent claim or complete
attack claim is allowed without a completed recovery and a matched measured
native baseline.

## Literature and evidence boundaries

The factor-base/full-relation/rank gate follows Claus Diem, *On the discrete
logarithm problem for plane curves* (J. Théorie des Nombres de Bordeaux 24
(2012), DOI <https://doi.org/10.5802/jtnb.815>). The large-prime graph context
is Gaudry--Thériault--Thomé, *A double large prime variation for small genus
hyperelliptic index calculus* (2004),
<https://members.loria.fr/PGaudry/publis/DoubleLargePrime.pdf>. The retained
correspondence construction also cites Tian, arXiv:2007.03172, and Milio,
arXiv:1709.06063; this experiment does not claim a new construction theorem.

`scripts/research-kb status` found no executable in this checkout. Conductor
is also unavailable. This run therefore makes no repository-KB novelty claim.
All outputs have producer-unverified or unsigned separate-arithmetic standing
and remain `[pcc:unverified]` unless independently signed later.

## Execution envelope

Run locally on one allowed CPU with a 1 GiB virtual-memory cap per executable
and explicit timeouts. This is a reproducible functional and cost diagnostic,
not an admitted isolated performance benchmark. The user's instruction to run
all four requested tracks authorizes this local completion despite the older
EKS default; the missing local EKS skill and unavailable Conductor are recorded
rather than fabricated.
