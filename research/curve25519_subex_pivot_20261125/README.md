# Curve25519 subexponential pivot

Date: 2026-11-25.  This note closes the fixed-arity pair-image route for the
stated **total expected** `r^o(1)` goal and records a focused audit of the
growing-arity tensor recursion.  It does not claim a new ECDLP algorithm or an
unconditional proof of the external contraction theorem.

## Decision

The operational pair-image result remains useful as a finite algebraic
diagnostic, but an `o(d^2)` target-conditioned common-root routine is no longer
the next exponent-moving target by itself.  Fixed arity fails before its
per-target algebra is charged.

Let `B` be the number of signed factor-base elements, let `m` be a fixed
relation arity and let the prime subgroup have order `r`.  At most

```text
1 + B + ... + B^m
```

group elements have a decomposition of arity at most `m`.  A uniform target
therefore succeeds with probability at most `O(B^m/r)`.  Producing `Theta(B)`
rows needs at least

```text
Omega(r / B^(m-1))
```

target attempts, independently of the decomposition oracle's cost.  Total
subexponential work also requires `B = r^o(1)` (the matrix has `Theta(B)`
columns), so every fixed `m` gives `r^(1-o(1))` attempts.  Symmetry can change
constant factors and polynomial powers of `B`; it cannot clear this counting
gate.  The surviving routes must use growing arity or change the target
distribution/factor-base correspondence in a way that invalidates the uniform
coverage model.

For the measured `m=3` split, the ordinary pair table gives the more concrete
model

```text
setup + relation search = Theta(B^2) + Theta(r/B)
```

before linear algebra: `Theta(r/B^2)` targets and a `Theta(B)` scan per target.
It is minimized at `B` of order `r^(1/3)`, for `Theta(r^(2/3))` work.  The exact
squarefree degree-`B^2` pair image measured by
`EXP-C25519-PAIRIMAGE-GATE-001` explains the setup term.  Fast special
resultants can make construction quasi-linear in their degree, but emitting a
degree-`B^2` polynomial still emits `Theta(B^2)` field coefficients.  Fast
modular composition applied to the natural tensor quotient likewise sees
dimension `Theta(B^2)`, not `Theta(B)`.

These are upper-model and counting conclusions, not an unconditional lower
bound for every coordinate-aware relation generator.  In particular, a
nonuniform target generator with proved useful-row density would need its own
analysis. [pcc:unverified]

## Focused D.4.6--7 child-call audit

The growing-arity route already has the conditional prime-field rate

```text
2^O(b/m + m*b/sqrt(log b)),  m = Theta((log b)^(1/4)),
```

hence `2^O(b/(log b)^(1/4))`, provided the general Boolean tensor contraction
theorem D.1 is correct and applies with uniform construction/entry costs.  This
route covers fixed-cofactor prime-field curves, so it is the relevant
asymptotic family for Curve25519's prime subgroup.  Its constants do not imply
a practical attack at 255 bits.

The source checked here is OpenAI/math commit
`42907c9e999cc00d6abe7a50bfc1023250edd1b9`, file
`build/quantitative-contraction.tex`, SHA-256
`671642d7b53154d92344e8c4be0240f18929632ebcfdf73b07c3e9939b873860`.
The local check covered the transition in D.4.6--7 from one mode tuple to its
group children:

1. A crossing mode has one target group and one source group.  Coefficient
   extraction therefore separates over target-group row products, while its
   substituted linear form uses only source-group column bits.
2. Multiplying the group contractions reconstructs each retained mode
   monomial exactly.  Terms of weight at least the working precision vanish
   modulo `2^p`, so enumerating only lower-weight tuples is valid.
3. A new packet entry is evaluated from at most `L` affine row factors plus
   source-form powers.  With polynomially many terms per factor, the direct
   coefficient traversal costs `exp(O(L log s))` time and polynomial space.
   The source guard `L <= s^(1/1000)` places this inside the theorem's
   `exp(O(s^(9/10)))` entry allowance.
4. A new description contains packet-local data, the chosen mode tuple,
   interpolation data and creation precision.  It contains no callback to a
   parent evaluator.  Retained tensors use immutable creation-time
   descriptions and canonical lifts, so entry routines do not compose with
   recursion depth.

No contradiction was found in this local transition.  The native
`hashed-ecdl-tensor` controls were replayed with Rust only:

```text
cargo test --locked --release \
  --manifest-path crates/hashed-ecdl-tensor/Cargo.toml \
  --lib contraction::recursive::coupled_controls -- --nocapture

5 passed; 0 failed
```

Those controls cover parallel/correlated ports, quadratic incoming modes,
outgoing form powers, two taper levels and a nested child whose older packet
keeps its creation precision.  The fourth control forces three nested active
contractions, records a nonempty child visit at depth three, and matches the
independent direct count.  It uses the production deformation, child,
interpolation and recovery routines with the smaller diagnostic taper
`u=1,a=1,L=2`; the `a=2,L=4` preflight exceeded 60 seconds and is not retained
as a routine gate. The executed callback tree now also serializes and
independently verifies one schema-2 factorization certificate at every active
visit through depth two: 1, 20, and 412 certificates, respectively, totaling
390,237 bytes. The three unique depth records have working precisions
`3,67,131`, one mode, two tuples, and tuple-log2 ceilings `15,60,85`.
These are bounded exact controls under non-strict diagnostic recursion; the
one-edge child does not meet the source shrink premise, so this is not a live
strict history or a proof of the asymptotic induction. `[pcc:unverified]`

A production-path control closes the corresponding finite representability
question: `Setup::new(usize::MAX,0)` cannot return recursive parameters at any
depth. Universally, every allocated graph has
`lambda<=usize::BITS<128*1024`, so the source schedule has root `u=0`.
Consequently no larger allocated Rust fixture can become the missing strict
history. The next bridge must use an implicit/symbolic graph representation
and receive a fresh refinement and cost audit. `[pcc:unverified]`

A heterogeneous attempt with a two-taper `u=2,a=2,L=4` root and two compact
nested levels remained live past 90 seconds and was interrupted without a
result.  Thus the fast two-taper one-level and three-level one-taper controls
have not yet been composed in one retained finite test. [pcc:unverified]

The finite counting and pair-split formulas are independently executable in
`crates/hashed-ecdl-tensor/src/bin/curve25519-subex-gate.rs`.  It uses exact
integers for both the existing order-131203 miniature and Curve25519's 253-bit
prime subgroup; its unit controls include the exact Curve25519 power-of-two
optimum.  The standalone crate keeps this gate independent of unrelated root
library build failures on the sparse research branch.

The exact finite output puts the scale in one place:

| group | order bits | best power-of-two `B` | pair-split work bits, before LA | ceil(work / sqrt(r)) |
| --- | ---: | ---: | ---: | ---: |
| order-131203 miniature | 18 | `2^5` | 13 | 15 |
| Curve25519 prime subgroup | 253 | `2^84` | 170 | 8,796,093,022,208 |

The full-size probe at `B=2^16` has an exact fixed-arity target-attempt lower
bound of 220 bits.  This is a coverage bound, while the 170-bit pair-split row
is the stated uniform-occupancy cost surrogate.  Both remain far above the
253-bit group's square-root scale before charging linear algebra.

## New target

The next acceptance gate is a **source-bound active-call cost certificate**,
not another fixed-arity solver tweak.  For every actually constructed child it
must bind, in one induction:

- the checked leaf, degree, packing and shrink guards;
- inherited and creation precision, including rational intermediate widths;
- old vertices, packet vertices, isolates, mode tuples and description bits;
- construction work and the number/cost of packet-entry evaluations; and
- the depth-first branching product through all active depths.

The target theorem is a fixed-constant bound of the form

```text
total bit work <= (s + description_length)^C
                  * 2^(C*s/sqrt(log s))
```

with `C` independent of the recursion depth and input instance.  A precise
counterexample to one induction premise is equally decisive.  Passing this
gate would retire the largest remaining conditional step between the existing
growing-arity ECDLP reduction and an independently supported asymptotic
subexponential result; failing it would identify the exact theorem repair
needed.

### Active-call certificate component

The first finite component of that gate is now executable in
`tensor-active-call-audit`.  For current edge count `M`, packet count `K`,
packet length `L=2^a`, active valuation `i`, interaction distance
`D=L/2^i`, retained levels `u` and precision `p`, it checks `KL<=3M` and
certifies

```text
n = K*2^(i+1),             n*D <= 6M
log2(number of mode tuples) <= 5*ceil(sqrt(n*p)).
```

The second inequality follows from the weighted generating function: for at
most `n` variables of each positive weight, evaluation at `exp(-theta)` gives
`ln N <= theta*p + 2n/theta`; choosing `theta=sqrt(n/p)` and converting to
base two is below the stated integer constant.  Consequently, whenever the
precision induction supplies `p <= c*M*D/u` for a fixed `c`, this finite bound
is `O(sqrt(c)*M/sqrt(u))`, exactly the branching exponent required in D.4.7.

The certificate also bounds all group-child invocations over the active nodes
and interpolation samples, the new packet-description slots, and the
coefficient-choice leaves of a packet entry.  The default exact fixture
`M=64,K=8,a=u=2,i=0,p=128` reports:

```text
mode tuple log2 bound                  230
whole-call group-child log2 bound      248
packet description slots            20456
packet-entry choice log2 bound          44
ceil(p*u/(M*D))                          1
```

Seven native dimension/work controls pass, including exact enumeration of
small weighted tuples.  This closes the local exponent algebra conditional on
the packet-capacity and precision premises.  The following components bind
those premises to recursive histories and price the remaining arithmetic.

The standalone factorization certificate now carries the schema-2 tile period
`tau` and independently validates the same local counts. Nonempty mode columns
must occupy one residue modulo `tau`; duplicate `(packet,weight,residue)` keys
are rejected. Exact independent tuple reconstruction then enforces

```text
Q <= K*tau*(p-1),
log2(T) <= 5*ceil(sqrt(K*tau*p)).
```

The bounded positive controls cover 100 three-edge, 132 four-edge, and 364
five-edge serialized certificates. This joins the finite factorization
evidence to the active-call dimension ledger without trusting the producer's
reported `Q` or `T`. It does not yet join the separate packing and precision
premises to every node of an arbitrary recursive history. `[pcc:unverified]`

The same accepted certificate now exposes a canonical endpoint-group
projection: schema/radix/counts followed by the exact row and column group of
every parent edge. `GROUP_ASSIGNMENT_ARTIFACT.md` and the matching Lean module
check shape and ranges, preserve exact typed lookup values, and instantiate the
formal group-fiber split to prove total endpoint mass `2M` for the imported
arrays. That first artifact deliberately leaves packet ownership, scalar/mode
values, and child tensor semantics separate. `[pcc:unverified]`

`PACKET_ASSIGNMENT_ARTIFACT.md` now closes the next finite indexing layer. A
native projection derives one packet owner per parent edge and rejects missing,
duplicate, or out-of-range ownership. Its joint projection with the group
artifact has a checked Lean importer that aligns edge counts, preserves exact
typed packet owners, proves both endpoint incidences share their edge owner,
and instantiates the generic complete packet/group child-family factorization.
Concrete packet entry values, modes, tensors, and contraction semantics remain
outside this artifact. `[pcc:unverified]`

`PACKET_LAYOUT_ARTIFACT.md` binds the next order-sensitive layer. The native
projection exports the exact slot of every edge plus all packet lengths; the
checked Lean bundle aligns those arrays with packet ownership, proves every
slot in range, rejects duplicate `(packet, slot)` positions, preserves exact
typed slot values, and gives both endpoint incidences the same edge slot. This
pins the layout needed for the native row-then-column packet-table order.
`[pcc:unverified]`

`PACKET_TABLE_ORDER_ARTIFACT.md` now binds that order. A fixed-width native
projection emits all `2M` endpoint incidences in group-major, packet-major,
row-then-column slot order. The checked Lean bundle aligns it with the complete
group and packet-layout artifacts, checks every source group and owner,
canonical block transitions and positions, strict slot order, and distinct
bounded endpoint codes.
`[pcc:unverified]`

`PACKET_TABLE_KEY_VALUE_ARTIFACT.md` now binds the next serialized layer. The
native key projection exports the complete coefficient-tuple array plus every
table in canonical tuple/group/packet order, with arity recomputed from the
incidence artifact and exactly `2^arity` masks. The value projection exports
every ring coordinate in table/mask order as fixed-width little-endian 32-bit
limbs. Checked Lean bundles align table and value counts, reconstruct natural
coordinates, and enforce degree, limb, and precision bounds. Proving that each
imported value equals the formal packet polynomial is discharged below for the
conditional fixture and remains a separate obligation for other bundles.
`[pcc:unverified]`

`PACKET_POLYNOMIAL_DATA_ARTIFACT.md` now binds the complete input side of that
polynomial. The native projection exports every packet weight matrix, ordered
mode header, mode-row extension element, and mode-column scalar with lossless
fixed-width limbs. Its checked Lean bundle aligns degree, precision, packet
lengths, modes, slots, and endpoint groups with the table-value bundle; it
also checks per-mode record counts, unique `(mode,slot)` keys, nonzero values,
and target/source placement. The remaining step is semantic evaluation and
equality for each additional bundle, not discovery of another unbound
coefficient array; the conditional fixture is closed below.
`[pcc:unverified]`

`PACKET_POLYNOMIAL_SEMANTICS.md` now defines that evaluator. It derives typed
row/column incidence fibers and incoming/outgoing mode fibers from the checked
bundle, decodes weights and sparse coefficients into the formal extension
ring, reconstructs mask signs and tuple exponents, and names the exact claimed
value versus expected-value equality as `TableSemantics`. A new kernel-checked
theorem factors the complete row expansion into explicit row-choice
coefficients times mode source monomials and specializes it to the imported
fibers. `PacketTableNativeReplay.lean` adds executable natural-coordinate
zero/one/add/subtract/multiply/power operations with quotient-decoding proofs,
then checks a two-row base-two mixed-radix loop that accepts assignments
`[1,2]` and returns exact coordinates `[6,7]`. The generalized replay proves
that bounded mixed-radix counters are equivalent to typed row selections,
identifies native mode counts with `selectionMultiplicity`, decodes the row
sum to `packetRowCoefficient`, and derives `TableSemantics` for the imported
conditional three-edge fixture. `[pcc:unverified]`

The conditional certificate projection is now a shared native/Lean fixture:
the release test regenerates and byte-compares its 463 fields, while the Lean
joint importer accepts the source-bound literal as a valid degree-four,
precision-five bundle with two packets, two modes, and eight weights. The
new `PacketTableCoordinateReplay.lean` evaluator executes the complete raw
table/mask loop and kernel-checks equality of every retained coordinate with
the claimed values. Decoder theorems now cover list sums/products, scalars,
weights, sparse rows/columns, local and incoming terms, outgoing forms/powers,
and claimed entries. The mixed-radix bijection and finite reindexing theorems
now close the row-coefficient bridge, while the executable coordinate result
and decoder chain compose to the fixture's formal `TableSemantics` theorem.
Child-tensor semantics, recursive-history composition, and the external
contraction theorem remain separate.
`[pcc:unverified]`

`PacketChildTableSemantics.lean` now derives typed endpoint group/packet
functions from the same conditional packet bundle and composes its
`TableSemantics` theorem with the complete child-family Fubini factorization.
The result rewrites imported table entries to formal expected entries across
the full factored sum. The generic result still accepts an explicit coordinate
adapter. For the conditional fixture, a concrete adapter now computes the
tuple-zero group/packet tables, the exact six endpoint-record correspondences,
and every assignment mask; transparent finite proofs establish the canonical
bounds, endpoint codes, and selected bits. The specialized theorem therefore
has no coordinate-adapter premise. Its retained old-tensor term is now the
definitionally constructed product of typed retained vertex-entry tables over
joint port assignments, with a dependent equivalence proving that the vertex
ports partition the complete group-incidence fiber. The currently serialized
child provenance checks sources, degrees, creation precisions, and port
indices. The standalone `retained_tensor_certificate` now additionally binds
each source table to deterministic bytes from the existing
`PredicateProgram`. Its separate parser admits constant/not/and/or plus the
production `LessThanBit` and `IntegerAddBit` operations, rechecks program shape,
one-bit arithmetic words and one-use port coverage, and evaluates every
assignment before checking the creation-precision element and its coordinate
lift. The six conditional tensors are two callback-free unary programs from
each of the constant, comparison and addition families for `port = true`, so
each source table is nonconstant `[0,1]`; program-port, arithmetic-width,
in-range program/value, noncanonical-source, and lifted-coordinate mutations
all fail. Programs extracted from the live encoder agree with the independent
parser on every assignment, and comparison/addition relations pass the forced
packet-recursion control. The schema-3 retained projection contains 364
program bytes and 537 fields; a 1,003-field joint witness binds it to the
unchanged 463-field packet prefix. `RetainedTensorArtifact.lean` checks exact
constant/comparison/addition bytes and offsets, formal program results, canonical source
coordinates, topology, and lifted coordinates. The fixture theorem constructs
`conditionalRetainedTensorData` from that artifact and takes no retained-data
parameter. This closes the opaque-callback boundary for the finite conditional
source through the finite bit-arithmetic operations; Fourier and product-carry
programs, packet/equality source tensors, and arbitrary recursive histories
remain open.
`[pcc:unverified]`

An object-level cross-check now makes the packing boundary explicit. Of those
596 partition certificates, 285 satisfy `K L<=3M` and match the independent
BigUint `NodeDimensions` result field for field; 311 fail that source premise
and remain algebraic controls only. The next gate therefore targets actual
recursive histories, not a larger fixed-edge certificate census.
`[pcc:unverified]`

### Uniform source-history bridge

The capacity and normalized-precision premises are now bound to the successful
source path at the scalar-invariant level.  Production packing calls
`pack_labels(..., enforce_bounds=true)`, which rejects unless
`K*L<=3M`.  The remaining precision bridge combines the finite-history
bound already proved in
`research/hashed_ecdl_precision_history_20261123` on `origin/main`.
[pcc:unverified]

```text
p_d <= 81*s*2^A,
```

with two checks enforced by the actual recursive source: an evaluated child
has `8*M_(d+1)<=M_d`, and a call is active only above the root-fixed leaf
cutoff `floor(s/h)`, where `h=floor(sqrt(lambda))` and
`lambda=ceil(log2(s))`.  Therefore every possible active depth satisfies

```text
8^d < h.
```

For the source scale `u_d=floor(lambda/(2^17*2^d))`, this implies the stronger
bound `u_d>=32` whenever `lambda>=2^26`.  If `d<=4`, the threshold gives
`u_d>=2^(26-17-4)=32`.  If `d>=5`, activity gives
`lambda>2^(6d)` and hence

```text
u_d >= 2^(5d-17) >= 2^d >= 32.
```

Thus `2^d<=u`.  Since `lambda<2^(17+d)(u+1)` and `u+1<=2u`, it follows that
`h<512u`.  The base cases at `u=32`, followed by factor-at-most-two induction,
give the first inequality below.  For the second, the ratio
`(A+2u+1)/2^A` decreases for every integer `A>=0`, so `A=0` is worst; its
`u=32` base case and the same induction give

```text
81*h*u <= 2^(u+1),
8*u*(A+2*u+1) <= 2^(A+u+1).
```

These are exactly the inherited-precision and evaluation-loss absorption
conditions for the existing finite-history endpoint.  Together with the
native taper term they give the uniform local bound

```text
p_next*u <= 34*M*2^(A+2*u-i)
```

at every possible active child history above the threshold. The scalar
absorption and final constant-34 composition are now independently
kernel-checked in the pivot's pinned Lean project by reusing the exact retained
precision model and finite-history theorem. This remains an unverified producer
composition until a native path witness supplies the recurrence, shrink,
active-cutoff, scale-floor, and leaf-comparison inputs. [pcc:unverified]

The exact-integer Rust certificate is `tensor-history-audit`.  At the first
claimed threshold `lambda=2^26`, it enumerates the only five depths not
excluded by shrinkage:

| depth | `8^d` | `u_d` | inherited absorption | evaluation absorption |
| ---: | ---: | ---: | :---: | :---: |
| 0 | 1 | 512 | pass | pass |
| 1 | 8 | 256 | pass | pass |
| 2 | 64 | 128 | pass | pass |
| 3 | 512 | 64 | pass | pass |
| 4 | 4096 | 32 | pass | pass |

The negative control `lambda=2^23` reaches `u=16` and `u=8`; both fail
the inherited absorption check, so the certificate distinguishes the missing
margin rather than accepting every schedule.  The focused native suite now
passes 14/14 controls. [pcc:unverified]

`SYMBOLIC_HISTORY_CERTIFICATE.md` now separates this transcript from its
producer. A standalone module reconstructs the five-depth schedule, both
precision absorptions, geometric path comparisons, packet-entry absorption,
and final constants from a stable 7,718-byte JSON fixture. Schema 6 additionally
checks the chain from `K L<=3M`, `tau D=2L`, and `p u<=34 M D` to
`n p<=204 M^2/u` and tuple exponent constant `80`. Every depth now binds the
normalized family `M=uL`, `K=3u`, and `p_i=34L(L/2^i)` at both coordinate
endpoints. The independent verifier reconstructs and checks the exact
identities `KL=3M`, `tau D=2L`, `nD=6M`, `pu=34MD`, and
`npu=204M^2`; the closed-form tile/distance schedule covers the full coordinate
range. It imports neither the producer dimension audit nor
contraction/packing/factorization code. Schema 6 also binds provenance
description multipliers `11,3,7,14`, proving the complete finite trace has one
tuple factor and polynomial structural overhead without changing constants
`96`, `290`, or `148480`. Schema, missing-depth,
precision-transition, normalized-dimension, source-constant, and final-constant
mutations are rejected. This is an independent normalized scalar replay, not
graph realization or a proof of the external theorem.
`[pcc:unverified]`

Schema 6 also makes the strict child edge/degree implication explicit. Source
group balance contributes at most `3M/64` endpoints from each side, hence a
child has at most `6M/64` edges and `8*6=48<=64` proves eight-fold shrinkage.
Old vertex degrees are preserved and packet vertices have degree at most `2L`,
which the source guard bounds by `delta`. The verifier reconstructs all seven
constants and reports strict packing shrink as certified, conditional on the
packing/object premises. `[pcc:unverified]`

On the finite side, the standalone factorization module now provides the same
scalar interface for an accepted schema-2 object. Given `(a,u,i)`, it
reconstructs `(M,K,L,tau,D,p)`, requires uniform packet length, checks
`KL<=3M` and `nD<=6M`, reports or requires `pu<=34MD`, and recomputes the
mode/tuple ceilings. All 285 source-admitted certificates in the 596-case
bounded corpus agree
field-for-field with the separate BigUint audit; the other 311 remain explicit
capacity-failing algebraic controls. This connects serialized evidence to the
symbolic dimension vocabulary without claiming graph provenance.
`[pcc:unverified]`

`PACKING_PROVENANCE_CERTIFICATE.md` now closes the next finite part of that
boundary. A separate schema-1 object serializes the labeled bipartite edge
skeleton and packet orientation patterns. Without importing graph or packing
code, its verifier reconstructs every label class, padding/copy index, packet
slot, and active endpoint group, then requires exact agreement with the
schema-2 factorization certificate. Every producer path in the 596-case corpus
and the executed diagnostic performs a serialize/parse/round-trip/replay gate.
A dedicated admitted three-edge control also replays the actual greedy
conditional-expectation label choice, first-minimum tie breaking, variance
inequality, packet capacity, and every-coordinate group balance. This proves a
complete finite path from an edge skeleton to packet/group objects, not a
uniform arbitrary-size theorem, asymptotic graph realization, or the external
contraction theorem. `[pcc:unverified]`

The formal objective model now executes the same ascending-label,
strict-improvement first-minimum fold rather than only accepting an abstract
minimizer premise. A generic theorem proves the selected cost is at most every
candidate cost; exact row and column corollaries feed that receipt into the
conditional-objective averaging proof and show each executable choice is
nonincreasing. Equal costs retain the earlier label by construction.
`SparseLabelScore.lean` now proves the first compression layer used by the
native incidence labeler. Strict first-minimum selection is invariant under a
label-independent offset and positive scale; updating either side splits every
equality potential into a fixed term plus two directed selected-label
interactions; and the full row or column candidate objective is exactly its
fixed offset plus `2q` times the directed interaction score. The checked
artifact replay evaluates that score and uses the proved affine identity to
recover the original quadratic first minimum, including ties. On the shared
32-edge strict fixture this reduced the best observed cold artifact-module
build from 229 seconds to 145 seconds (about 37%).
`IncidenceBucketScore.lean` now proves the next split as well. While columns
are unknown, the row score is exactly the current degree times the selected
label-bucket degree plus `(q-1)` times the shared-right-port overlap obtained
from right-endpoint incidence buckets. Once all rows are fixed, the column
score is `q` times the row-label incidence-profile dot product. Positive scale
invariance removes that final factor without changing ties. The artifact
checker now evaluates these source-shaped scores, reducing the best observed
cold build to 55 seconds. `BucketStateReplay.lean` now gives
those auxiliary maps an exact invariant: empty maps equal all-unknown
assignments, every row/column insertion equals extending the partial assignment
by the selected label, and state-based scores equal the proved extensional
incidence formulas. A fuel-bounded native-order fold now threads those states
once through all rows and then all columns; its soundness theorem maintains
the prefix invariant at every step, and strong induction proves its accepted
arrays equal the original recursive executable schedule. The artifact checker
uses that fold, reducing the best observed cold module build to 52 seconds.
The exact-boundary CSV is embedded as bounded elaboration-time chunks and
reassembled into the same public string view. Kernel reduction over the
chunked character view cuts the parse receipt from 23 seconds to 8.6 seconds.
The parse, row replay, column replay, and source guard remain separate parallel
modules, while one final join module replaces the former serial trace/parser
pair. A forced rebuild of the complete certificate path took 27.82 seconds wall
clock, down from 40.94 seconds (32.0%), meeting the sub-30-second end-to-end
target. This is a proof-build optimization, not a stronger attack claim.
`[pcc:unverified]`
The formal layer now constructs that complete arbitrary-finite sequence itself:
well-founded recursion labels rows in native order from their exact prefixes,
then labels columns from the fixed rows and preceding column prefix. The
complete executable schedule is proved nonincreasing and feeds directly into a
new class-cap endpoint under the strongest source guard, with no supplied label
or minimum-family premise. The native schema-3 verifier now exposes one
overflow-checked canonical flat-projection function and constructs that
projection before accepting every producer round trip in the 596-case corpus.
The admitted three-edge projection binds endpoint quadruples and selected
labels from that same function to the executable model. Lean parses and bounds it,
requires the same nonzero radix and active-coordinate range as the native
provenance verifier, proves the typed endpoints are the
serialized indices, proves the typed row and column labels retain their exact
serialized natural values without modulo wrapping, and kernel-replays the
nontrivial row `[0,1,0]` and column `[0,0,1]` traces. For every successfully
replayed artifact, the parsed label arrays now feed directly into the strongest
source-guard class-cap theorem; the caller supplies only degree caps and the
guard. A stricter generic importer now recomputes both endpoint degree caps and
the natural-number source-class guard from the projection itself, casts the
guard to the formal real inequality, and reaches the same class cap with no
remaining premise. Its trace checker evaluates each serialized prefix as an
auxiliary assignment, and well-founded induction proves those local checks equal
the original recursive executable schedule. A second shared degree-one matching
with two labels and 32 edges meets `M=2(q^2)^2 delta` at equality; both the native
verifier and the Lean strict parser accept that exact projection. The three-edge
fixture remains proved to fail the stronger parser. These are finite
code-to-model controls plus generic native export and checked-import endpoints,
not a uniform arbitrary-size Rust-to-Lean semantic refinement.
`[pcc:unverified]`
Independently of those concrete controls, the formal artifact now exposes its
own canonical header/edge/row/column projection. The unchecked parser is proved
to recover every artifact with the declared edge and row split lengths; the
checked, replayed, and strict source-guard parsers are proved to recover every
artifact satisfying their respective formal predicates. This closes the
arbitrary-finite Lean encoder/parser round trip. In the converse direction,
every successfully parsed flat list re-encodes exactly, including its complete
suffix, so the checked importer admits no alternate canonical representation.
The cross-language Rust-to-Lean compiler and serialization refinement remains
open.
`[pcc:unverified]`
The three importer layers also have exact iff specifications. Checked parsing
is precisely canonical projection plus well-formedness and bounds; replay adds
only the formal trace predicate; strict parsing adds only the formal source
guard. This turns the remaining Rust bridge into an explicit named-predicate
obligation rather than an opaque parser-refinement claim. `[pcc:unverified]`
The native side now exposes that obligation through a borrowed
`LabelProjectionView`: named schema/radix/packet/coordinate/conditional/cap
fields plus borrowed edge, row-label, and column-label arrays, with checked
length arithmetic and integer conversion before flattening. Lean now models
the same source shape as `PackingLabelSource`; each structured edge contributes
exactly four fields, and its native-order projection is definitionally the
artifact projection. Source-shaped iff theorems cover checked, replayed, and
strict import. Their base conditions are now explicit `WellFormed` and
`Bounded` propositions over the named source fields, structured endpoint
records, and label arrays; artifact Boolean checks are proved equivalent to
those propositions. This is source-interface alignment, not a proof of Rust
compiler, allocator, conversion, or serialization semantics.
`[pcc:unverified]`
The positive 32-edge boundary fixture is now represented directly as a
structured `PackingLabelSource`; its converted artifact is field-for-field
the existing witness and its native-order projection passes strict import.
For any strict source view, the formal artifact recomputes the finite maximum
class directly. Strict acceptance bounds that maximum, and the exact native
`ceil(maximum/length)*length` formula is proved at most `maximum+length`.
The rounded-height composition therefore no longer accepts a selected maximum
class or padded-height inequality from the producer. Its explicit producer
inputs are `length*class_count<=edges` and the two-sided child-incidence bound;
compiler/allocation/integer-conversion refinement remains open.
`[pcc:unverified]`
The native packing summary now reports its recomputed maximum, padded height,
and exact length-mass admission. Exact child replay reports row and column
incidences separately, checks their sum against the live child array, and
verifies `child*radix<=2*height*class_count` across the complete family. The
node verifier separately reports radix-64 shrink derived from those packing
facts and rejects disagreement with observed eightfold shrink. A
natural-number Lean endpoint consumes the same two inequalities; arbitrary-size
Rust-to-Lean summary refinement remains open. `[pcc:unverified]`
The node summary also has a canonical eight-natural history-shrink projection.
Native code rechecks its radix, rounded height, length mass, and child bound.
The matching formal artifact has exact unchecked/checked round trips and feeds
the natural-number shrink endpoint only when aligned with a separately
strict-parsed packing source. This pins the compact interface while leaving
compiler, allocation, conversion, and serialization equivalence open.
`[pcc:unverified]`
The native joint exporter now concatenates that compact header with the full
packing-label projection. The formal bundle importer strictly checks both,
aligns parent edges, label classes, and maximum class internally, proves every
successful parse valid, and derives eightfold shrink from the parsed bundle
without caller-supplied alignment premises. The remaining cross-language gap
is equality of actual native output with this formal bundle, not a missing
formal summary/source composition. `[pcc:unverified]`

The independent native importer now uses the same auxiliary-state schedule as
the formal replay instead of its former quadratic edge-pair objective: row
degree/right-endpoint buckets followed by column row-label profiles. Its
test-only quadratic oracle agrees with both sparse implementations on all
3,280 ordered `3 x 3` multigraph controls through three edges and label
alphabets 1 through 4. The exact strongest-boundary degree-one matching family
now passes natively at `a=1,2,3,4`, reaching `M=131072`, `D=256`,
maximum class 512, and 8192 packets at the largest rung. The three new rungs
take 0.71 seconds together after compilation and use 15,810, 450,038, and
13,496,226 charged steps. This remains finite scaling evidence rather than a
uniform producer-family theorem. `[pcc:unverified]`

`CHILD_PROVENANCE_CERTIFICATE.md` extends the independent boundary through one
group child. From schema-3 parent provenance and the accepted factorization
object, its schema-2 verifier reconstructs retained old vertices including
isolates, stable parent tensor references, preserved old ports and creation
precision, one vertex per packet including isolated packets, packet creation
precision, row-then-column incidence order, and every child edge. It also binds
each packet vertex to the exact `(beta, group, packet)` coefficient table
already checked by the factorization verifier. Both groups of the admitted
three-edge control round-trip and replay exactly; port, precision, and tuple
mutations fail closed. Every producer path also replays every retained
`(beta, group)` child, covering the correlated fixture, all 596 three- through
five-edge certificates, and the executed diagnostic. The family verifier
requires exact Cartesian key coverage, rejects missing/duplicate children, and
checks `2M` child incidences per tuple plus exact packet-table coverage. It also
reports the actual eightfold shrink and `2L<=delta` degree guards, admitting
strict source refinement only when both hold at radix 64. The small finite
control correctly remains non-strict. The uniform arbitrary-size refinement
and external contraction theorem remain separate. `[pcc:unverified]`

`PROVENANCE_DESCRIPTION_ENVELOPE.md` counts the complete packing/child trace.
Exact family identities reduce its child portion to
`T R(2+Q+2K)+4TV+8TM` primitive atoms, with similarly explicit container and
field counts. The native producer checks 64-byte-per-structural-unit JSON and
actual-width canonical-binary ceilings on every path. The trace is therefore
`T` times a polynomial structural factor, not a second tuple exponential;
isolates remain charged through the original vertex-description length.
`[pcc:unverified]`

`NODE_REFINEMENT_CERTIFICATE.md` composes the accepted factorization, normalized
source dimensions, schema-3 packing provenance, and complete schema-2 child
family in one standalone verifier. It checks all cross-interface dimensions
and exposes a strict entry point that requires the actual radix-64 shrink and
degree guards. The admitted radix-2 fixture passes the full composed report but
is correctly rejected by the strict entry point. This defines a generic finite
refinement boundary; constructing a uniform strict family remains open.
`[pcc:unverified]`

`SYMMETRIC_SOURCE_FAMILY.md` gives the first explicit strict root construction.
With `N` vertices per side, `L` parallel edges per pair, and cyclic labels in
`q=64^a` buckets, every class is full, `KL=M`, group loads are exactly `M/64`
per side, and every child has `M/32` edges. A standalone exponent certificate
checks the actual `Setup` degree, `LD`, and `2D^2 delta` guards at the
schema-6 threshold and larger even root exponents. Children do not need to
retain this symmetric shape: the generic source-guard argument below closes
their packing and shrink bounds. `[pcc:unverified]`

`COMPOSITION_BOUNDARY_CERTIFICATE.md` independently replays that root beside
the symbolic-history transcript. It confirms the shared `lambda,u,a` schedule
and that exact `M/32` source children satisfy the history's `M/8` bound. It
also exposes the decisive non-identity: the root uses
`(M,K)=(2^lambda,2^(lambda-a))`, while normalized history rows use
`(M_norm,K_norm)=(u*2^a,3u)`. The standalone native checker rejects attempts
to promote schedule compatibility into dimension equality, graph realization,
external-theorem verification, or a total-work conclusion. `[pcc:unverified]`

`PARAMETRIC_REFINEMENT_CERTIFICATE.md` takes the next step without undoing that
separation. From explicit generic premises it reconstructs the variance/class
cap, `KL<=3M`, group loads, child numerators `4/64` and `6/64`, strict shrink,
degree preservation, and the `80 -> 96 -> 290 -> 148480` cost ledger through
all five retained threshold depths. Its summary keeps
`generic_premises_remain_assumed=true`; graph realization and the external
theorem remain false. `[pcc:unverified]`

A pinned Lean 4.35/mathlib replay now kernel-checks the same downstream
real-inequality and ledger chain. It makes the parent-size nonnegativity and
positive-dimension cancellation conditions explicit. It also derives
`nD<=6M` from `KL<=3M` and the exact power-of-two tile/distance identity for
every admitted coordinate and composes the existing finite precision-history
theorem with uniform absorption to obtain `pu<=34MD` from explicit path facts;
it also checks the generic packet row expansion, mode-fiber regrouping,
group-assignment Fubini identity, 2-adic weight product, and high-weight
truncation used in C1. The typed child specialization groups row choices by
their complete mode-exponent vector, proves exact `2M` endpoint mass, and
factors complete packet/group Boolean tables with opaque retained-old-tensor
terms. The replay also checks the nilpotent truncated geometric inverse behind
the scalar mode expansion. The scalar proof now retains the exact
geometric remainder, derives the normalized tile shift `2^(i+1-v)j`, and proves
that Rust's outer `2^(a+1-v)` factor kills the first omitted coefficient under
the source guard `v<=i<=a`. Its axiom audits contain only Lean/mathlib's
standard `propext`, `Classical.choice`, and `Quot.sound`. Native graph and
history bindings, a formal refinement from concrete Rust scalar/mode/child
objects to these typed values, and the remaining external theorem
refinements are not discharged by this replay.
`[pcc:unverified]`

The native scalar boundary now has a separate serializable
`CauchySourceWitness`. It exposes the actual stored base, numerator unit, and
complete `(difference, valuation, inverse)` factor map, plus the exact monic
polynomial bit pattern and length-`d` lower-bit vector selected by `Ring::new`.
The standalone factorization verifier reruns that deterministic selection,
checks every lower bit, independently reconstructs the scalar values from
`(a,i,t,z)`, then checks every packet-matrix weight and every nonzero mode row
and column without importing deformation, packing, child, or recursive code.
The `L=4` fixture rejects altered polynomial or lower-bit data, valuation,
missing factor, inverse, numerator-unit, and active-coordinate witnesses, and
every executed-source
certificate path replays the witness before acceptance. Composing the accepted
packing-provenance packet pairs with that witness now reconstructs the complete
mode list in exact packet/tile/weight loop order, including every source-side
empty/zero suppression; a mutated packet pair changes the first expected mode
header and is rejected. This is native code-to-formula evidence, not yet a Lean
refinement theorem. `[pcc:unverified]`

A separate serializable `RingMultiplicationWitness` now narrows the native
arithmetic boundary. For canonical degree-`d` input and output coordinates it
reruns `Ring::new`, checks the exact polynomial and all lower bits, and then
independently replays the zero-fast-path nested convolution, retained-high
reverse reduction, and final truncation before comparing every product
coordinate, charging each executed product and reduction. The dense degree-4,
precision-5 control exercises both convolution and reduction, round-trips
through JSON, flattens the observed polynomial `19`, lower bits `[1,1,0,0]`,
inputs, product `[30,29,0,3]`, and exact transition counts `16/6`, and compares
them with the committed `ring_multiplication_witness.csv` artifact before
rejecting an altered output coordinate. This is bounded
concrete `Vec<BigUint>` code-to-transition
evidence; it is not a mechanized Rust compiler refinement or a universal Lean
instantiation. `[pcc:unverified]`

The same committed artifact now has a concrete kernel-checked Lean consumer.
The formal model reads it with `include_str`, parses its decimal fields with a
transparent digit/comma parser, and then constructs a typed
`RingMultiplicationArtifact`. That second parser derives four vector boundaries
from the encoded degree, rejects short, long, or non-Boolean records, and gives
the formal multiplication named lower-bit, left, right, and product fields
instead of positional offsets. A generic soundness theorem now proves that
every successful parse has all four vector lengths equal to its encoded degree.
The public canonical importer then recomputes the monic packed polynomial from
those bits and rejects any left, right, or product coordinate outside
`[0,2^precision)`. Its own generic theorem proves that every successful import
satisfies the complete Boolean canonicality predicate. A third transparent
boundary now recomputes the exact zero-fast-path convolution and descending
reduction over natural representatives, checks every serialized product
coordinate, and proves that its masked values cast to
`nativeProductCoordinates`. Lean kernel-checks that the committed record passes
this replayed boundary,
proves that its lower bits `[1,1,0,0]` give monic degree-four packing `19`
(`U^4+U+1`), and evaluates the audited source-shaped transition equations to
`[1,1,1,1]^2=[30,29,0,3]` in precision five. That equality now composes with
the universal `decodeNativeProductCoordinates` theorem, proving that the
record's named product coordinates decode to the quotient-ring product of its
named left and right coordinates. This removes manual cross-file constant
transfer for the fixed sample and makes arithmetic replay available to
arbitrary serialized records; it does not prove that compiled Rust execution
refines the Lean evaluator or authenticate a record's external provenance.
`[pcc:unverified]`

The canonical record interface is also no longer fixed to degree four. Generic
projections turn any imported lists into `Fin artifact.degree` lower-bit and
left/right/product coordinate functions over `ZMod (2^artifact.precision)`.
The earlier `parsedCanonicalRingMultiplicationArtifact_decodes_mul` theorem
isolates an explicit product equality. The new executable natural-number
transition model follows the same masked zero fast paths and reverse reduction,
maintains canonical representatives after every update, and proves
coordinatewise casting into `nativeProductCoordinates`.
`parsedReplayedRingMultiplicationArtifact_decodes_mul` therefore carries every
successful replayed import directly to quotient multiplication with no external
equality premise. The committed fixture kernel-checks through that generic
parser; the fixed `Fin 4` theorem is now only a concrete regression. The
remaining implementation boundary is a compiler refinement from Rust
`Vec<BigUint>` execution and its serialized output to this executable Lean
model.
`[pcc:unverified]`

A stronger selected-replayed importer now composes that arithmetic boundary
with the deterministic packed search. It requires degree at least two,
recomputes `firstIrreducibleBinaryPolynomial`, and checks every typed lower bit
against the selected packed value. Its generic certificate proves canonicality,
the exact selected polynomial, irreducibility of the actual precision-one
`binaryPolynomial` used by the quotient, and decoded multiplication in one
statement. The committed degree-four record passes this combined parser by
kernel computation. This authenticates arbitrary supplied artifact contents
inside Lean; it does not prove that Rust produced those contents.
`[pcc:unverified]`

A final metered importer now binds the two serialized counters as well. It
recomputes the exact number of nonzero input-pair products in nested loop order
and threads the changing natural-number buffer through the descending reduction
schedule before counting each executed set-bit subtraction. Its generic
certificate returns both counter equalities together with canonicality,
deterministic modulus selection, actual-modulus irreducibility, and decoded
quotient multiplication. The committed fixture kernel-checks at `16` products
and `6` reductions through this strongest parser. This checks every serialized
artifact field inside Lean; compiled-Rust refinement and external provenance
remain separate. `[pcc:unverified]`

The deterministic-polynomial boundary is narrowed both generically and for
this fixture.
A transparent packed-`GF(2)` model follows the native remainder, carryless
product, Euclidean gcd, Rabin squaring, and odd-lower-pattern search order. It
kernel-checks that degree-four candidate `17` is reducible, candidate `19` is
accepted, and `19` is the first search result; the typed artifact's polynomial
field is then proved equal to that selected value. Separately, Lean classifies
every relevant monic factor over `GF(2)` as one of two linear or four quadratic
shapes and proves that none divides `U^4+U+1`. The artifact's lower-bit vector
is proved to decode to that polynomial, so packed-search acceptance is paired
with an independent algebraic irreducibility certificate. The finite claim
that degree four returns `19` remains fixture-specific. Generically, a primitive
element of `GF(2^degree)` supplies an irreducible minimal polynomial; its support
packs bit-for-bit into an odd natural in the exact enumerated window. Predicate
completeness and an induction through the bounded search therefore prove that
the public search returns a result at every degree at least two, and that every
returned result has exactly the requested degree and is irreducible. A Rust
compiler refinement of the search remains separate. The packed lower bits are
now also proved coefficient-for-coefficient equal to the precision-one
`binaryPolynomial` used by the extension-ring presentation, so every selected
value defines an irreducible actual ring modulus, not only an irreducible
parallel packed decoder.
`[pcc:unverified]`

The packed-search model now also has a general coefficient-level semantics
boundary. At any fixed width, a natural number decodes to the polynomial whose
coefficients are its native `testBit` values; packed XOR becomes polynomial
addition over `GF(2)`; multiplication by `2^s` moves the represented
coefficients by `s` and leaves lower coefficients zero; and the complete native
carryless-product fold decodes to the same fold with XOR replaced by polynomial
addition. Width-extension stability and a whole-polynomial shift theorem then
identify that fold with ordinary polynomial multiplication whenever the left
packed value satisfies its explicit bit-width bound; the right width is the
native `log2(right)+1` loop bound. For remainder, each native XOR clearing step
is proved to add a monomial multiple of the decoded modulus and preserve
`modByMonic`; arbitrary bounded shift lists compose, and a transparent trace
replays the exact fuel recursion. The public remainder therefore preserves the
polynomial residue under explicit monicity, modulus-width, and trace-window
hypotheses. The aligned step is now also proved to clear the current top bit;
this discharges the trace-window hypothesis, proves `log2(value)+1` fuel is
sufficient, and shows the returned packed value is zero or has `log2` below a
nonzero modulus. Finally, packed decoding is proved to have
`natDegree=log2(value)` whenever the nonzero leading bit lies inside its window;
such a decoded binary polynomial is automatically monic. These facts upgrade
the residue theorem to an exact identity between the decoded native remainder
and mathlib `modByMonic`. A numeric bound on the native carryless fold then
aligns arbitrary wider windows, and its leading degree is proved additive for
nonzero inputs. The resulting endpoint covers zero and nonzero operands and
shows `gf2PackedProduct` decodes to polynomial multiplication followed by
`modByMonic` for every nonzero packed modulus. The result is now collapsed back
to its minimal `log2+1` decoding window and iterated: every native
square-and-reduce trace equals the matching polynomial Frobenius trace. A
separate reduction-power induction identifies that trace with the exact
`2^steps` power modulo the decoded monic modulus whenever the start is reduced;
the Rabin start is a native remainder, so that premise is discharged. This
proves the Rabin value trace. A separate Euclidean induction now shows every
packed remainder in the GCD loop strictly reduces the right degree, proves the
public sum-of-degrees fuel sufficient, identifies the returned packed value
with polynomial GCD, and proves the native `==1` guard equivalent to polynomial
GCD equaling one. Composing these facts through the Rabin Boolean control flow
is now also kernel-checked: minimal packed decoding is injective, every active
early guard becomes polynomial GCD one, and the terminal native equality becomes
equality of the decoded Frobenius values. Thus the public packed Boolean is
equivalent to an explicit polynomial semantic trace. The remaining external
step is converse completeness under the required degree and monicity
hypotheses. The recursive trace is also
unrolled into a single indexed family of every active Frobenius/GCD check plus
the final equality; for nonzero modulus the latter is proved to be exactly
`x^(2^degree)=x mod f`. Minimal-window XOR decoding and GCD invariance under
reduction now normalize every indexed guard too: for each active offset it is
exactly `gcd(f, x^(2^(offset+1))-x)=1` over `GF(2)`, with the implementation's
inner remainder removed. This is the complete standard Rabin criterion, while
the implementation checks the stronger all-half-degree family. A new
factorization argument shows those guards alone imply irreducibility: every
nontrivial factorization has an irreducible factor of degree at most half,
which would divide a guard declared coprime. Consequently a true public packed
predicate is now proved sound whenever `log2(polynomial)=degree` and
`degree>=2`. Conversely, irreducibility makes every positive subdegree
Frobenius polynomial coprime, reconstructs every native guard, and makes the
terminal `X^(2^degree)=X` comparison pass. Therefore the public packed Boolean
is now proved equivalent to genuine polynomial irreducibility on its native
exact-degree domain. Finally, induction over the odd-candidate search proves
that every returned value passed this Boolean predicate and has the requested
packed degree. Composing the two results certifies every successful public
search result as an exact-degree irreducible polynomial for `degree>=2`. For
existence, Lean constructs a primitive element of `GF(2^degree)`, proves its
minimal polynomial monic, irreducible, and of exact degree, packs its support
into a natural with exact decoder inverse, and places that odd value inside the
enumerated window. The search is therefore proved to return `some` for every
`degree>=2`. A generic coefficient bridge identifies those selected bits with
`binaryPolynomial 1 degree`, and hence proves the modulus used by the formal
extension-ring type irreducible for every selected result. Compiler refinement
to concrete Rust execution remains separate.
`[pcc:unverified]`

The formal coefficient ring is no longer left wholly abstract.
`lean/ExtensionRingModel.lean` defines the native power-basis shape
`(Z/2^p)[U]/f` for a monic binary polynomial, decodes fixed-length coordinate
vectors, proves coordinatewise addition and negation, proves `2^p=0` in the
quotient, and specializes the exact Cauchy cutoff with that premise discharged.
It also proves `U^d=-sum_j f_j U^j` and the exact one-step high-coefficient
subtraction performed by the native reduction loop. The loop induction is now
formal at the polynomial level: every logical step clears its targeted
coefficient, and every finite offset schedule preserves the quotient value.
Low coordinate vectors also decode exactly as quotient projections of their
coordinate polynomials; their decoded product is therefore the projection of
ordinary coordinate convolution followed by any verified reduction schedule.
The convolution product is also the exact nested finite `i,j` monomial sum
accumulated by the Rust loops; its coefficient at each buffer index is the
corresponding conditional pair sum, and it has no support beyond `2d-1` slots.
The zero-initialized mutable nested loops are formal too: both zero-coordinate
fast paths and every `i+j` update compose to exactly those final slot values.
The exact descending polynomial offsets `d-2,...,0` now preserve the quotient,
clear every target without later reintroduction, and leave no coefficient at
index at least `d`. One complete mutable reduction inner row is formal too: its
cloned-coefficient zero fast path and set-bit subtractions have exact slot
formulas, and the retained target plus all higher slots stay unchanged until
truncation. The complete reverse fold is now composed: every returned low slot
equals the logical reduced coefficient, the truncated coordinate polynomial is
the reduced convolution, and decoding it gives the quotient product. A
computable natural-number version now preserves canonical representatives,
refines that modular fold, and checks arbitrary imported product coordinates
before decoding. A mechanized concrete-`Vec<BigUint>` compiler refinement and
authenticated external record provenance still require formal work.
Deterministic polynomial selection and one accepted multiplication are
independently replayed by native witnesses, and one committed fixed-sample
artifact supplies its exact bits, named coordinates, and transition counts to
both Rust and Lean through the replay-checked formal record.
`[pcc:unverified]`

The formal replay also covers the `2M delta` bipartite degree-square budget,
the centered class-variance identity, and the conversion from the scaled
collision objective to every per-class cap, with isolates and parallel ports
represented in the degree data. The exact remaining graph-side lemma is the
native binding: Lean now checks the complete row/column sequence, initial and
final objective identities, scaled collision bound, and source-guard class cap
for arbitrary finite endpoint maps. The native producer and independent
importer now agree with the quadratic oracle on the full 3,280-case finite
control, while the checked projection exposes exact endpoint and label values
to the generic formal importer. A compiler-level semantic refinement from
arbitrary Rust producer objects to that formal projection remains separate, as
do factorization/precision realization and the external theorem.
`[pcc:unverified]`

`SYMMETRIC_CHILD_CLOSURE.md` now probes that boundary with the production
native Rust routines on a radix-two schedule `a=1,2,3`. An under-scale
`M=32<LD=512` child fails exactly at packet padding, while all four two-group
paths from the first guard-boundary root `M=512=LD` accept the next packing.
Their edge counts are
512/512/516/508, maximum class is always 10, padded mass is always 1024,
packet counts are 74--78, maximum one-side loads are 260--262, and maximum
degree is 32. The 508-edge path falls below the next `LD` guard and would use
the production fallback. This is finite radix-two evidence, not radix-64
recursive closure; it exposed the class inequality used by the generic proof.
`[pcc:unverified]`

`CONDITIONAL_LABEL_GRAM.md` derives the exact greedy score from sparse
incidence Gram forms. A 3,280-case exhaustive control now matches the original
ordered-edge-pair objective exactly in both the production labeler and the
independent sparse provenance verifier. The former 107.32-second single path now
takes 0.02 seconds and all four paths take 0.06 seconds in the warm debug
harness. This optimization exposes the right auxiliary variables for an orbit
analysis and independently preserves every label choice. `[pcc:unverified]`

The deeper default control follows all 16 radix-two paths through `a=5` at the
next `LD=32768` boundary. All packings pass: final edges are 32755--32786,
degree is 256, maximum class is 36--40, padded mass is 65536, packet count is
1188--1214, and maximum one-side load is 16406--16463. All 16 satisfy
`max_class*D<=2M`; seven remain above `LD` and nine become fallbacks. The
47.11-second control is still below the stronger `2D^2 delta` guard and is not
a strict-history witness. `[pcc:unverified]`

`PACKING_GUARD_CLOSURE.md` closes the producer-side recursive packing gap
without an orbit hypothesis. The independently checked variance identity is
`sum(c-M/D)^2<=2M delta`; the active guard `M>=2D^2 delta` forces every class
to satisfy `cD<=2M`. Together with `M>=LD`, this gives padded mass and `KL` at
most `3M`. Each coordinate/group on either side sums `D/64` classes and hence
has load at most `2M/64`, so a child has at most `M/16` edges. Old degrees are
preserved and packet degrees are at most `2L<=delta`. At the next call, either
`Setup` rechecks the same guards or production falls back exactly. Thus child
symmetry is unnecessary. The remaining local boundary is a parametric
refinement proof connecting generic node premises to the history ledger
without identifying its normalized exemplar with the strict root; the
external factorization/contraction theorem remains separate.
`[pcc:unverified]`

The same certificate now charges the schema-2 factorization-description
envelope. After the tuple factor, it bounds every remaining JSON/canonical
binary factor by
`Delta=2L+16(lambda+a+u+1)` and checks
`Delta*h*ceil(sqrt(u))<=2^(lambda-1)` at all five depths. Active-node size then
gives `Delta<=M/sqrt(u)`, using the final spare local unit:
`80+1+4+5+6=96`. This keeps the composed constants `290` and `148480`
unchanged while making description serialization explicit. The argument is
still conditional on graph realization and the external theorem.
`[pcc:unverified]`

This threshold is asymptotic: it means a root edge count on the order of
`2^(2^26)`, far outside the live `usize` representation and irrelevant to
practical 255-bit security.  It closes the uniform capacity/precision bridge
for the theorem path, not the complete cost theorem.  Ring operations,
interpolation, Hermite rational numerators/denominators, description bit
widths, and their composition over the recursive call tree are priced in the
next component.

### Arithmetic widths and recursion-tree composition

Those remaining source-cost terms now have an executable coarse certificate.
For one active call, let `J` be the total retained jet coefficients and
`q_max` the maximum tapered multiplicity.  The exact dimension identities
give

```text
J <= 8*M*L,                 q_max <= 4*M.
```

Every stored extension coefficient is canonical below `2^p), and the direct
ring multiplication has temporary width at most `2p+1`.  In Hermite
recovery, grid numerators and denominators are smaller than `2L`.  Thus one
rational multiplier has at most

```text
B = (J+q_max)*(a+1)+1
```

bits in its numerator and denominator.  Even allowing the output accumulator
to use the product of all `J` term denominators gives the conservative bound

```text
W = J*B + p + ceil(log2(J+1)) + 1.
```

This covers the unreduced common denominator; normalization by
`num_rational` can only reduce the represented values.  The direct
interpolation, series, reciprocal, quotient, and rational-operation counts are
also explicit polynomials in `M,L,p` and the fixed extension degree.  A
native control constructs the real small grids and rational multipliers and
checks every intermediate numerator and denominator against `B` and `W`.
[pcc:unverified]

The default arithmetic fixture `M=64,K=8,a=u=2,i=0,p=128`, extension degree
32, reports:

```text
stored coefficient bits                         128
ring multiplication temporary bits              257
binomial integer bits                            257
rational multiplier bits                       3649
rational accumulator bits                   3503179
direct interpolation ring operations      2172538584
recovery ring operations                    14206128
recovery rational operations                   63312
```

The large numbers are safe envelopes, not observed runtime or calibrated
machine operations.

For the call tree, `nD<=6M` and `p*u<=34MD` give
`np<=204M^2/u`.  The weighted-tuple bound plus the active-node, sample, and
radix factors is therefore at most `96M/sqrt(u)` bits per active call.
Along any root-to-leaf path,

```text
M_d <= s/8^d,
u_0 <= 4^(d+1)*u_d,
sum_d M_d/sqrt(u_d) <= 3s/sqrt(u_0).
```

Hence the product of active branching factors has exponent at most
`288s/sqrt(u_0)`.  Direct leaf enumeration adds one unit.  Packet-entry
coefficient traversal adds another: using `a<=4u_0`, its exponent is at most

```text
2^(4u_0) * (8+2lambda+5u_0) <= s/sqrt(u_0)
```

above the same threshold.  Packet descriptions, vertices including isolates,
ring/interpolation work, and the rational widths above are fixed-degree
polynomial factors; packet descriptions contain no recursive evaluator
callback.

The resulting producer-level source-cost envelope is

```text
bit work <= (s + description_length)^O(1)
            * 2^(290*s/sqrt(u_0))
         <= (s + description_length)^O(1)
            * 2^(148480*s/sqrt(lambda)).
```

The second line uses `u_0=floor(lambda/2^17)>=lambda/2^18`.  The constant is
deliberately loose and depth independent.  The exact schedule certificate
reports constants 96, 3, 288, 290, and 148480, with leaf, packet-entry, and
all depth comparisons passing at `lambda=2^26`.  The focused native suite
passes 12/12 controls. [pcc:unverified]

This reaches a subexponential **source-cost certificate**, not a verified
Curve25519 break.  It composes the retained finite-history result with the
actual Rust representation and control flow, but has not been independently
refined against every Rust execution or kernel-checked as one theorem.  The
general contraction theorem and its prime-field ECDLP reduction remain
external assumptions; the live `usize` backend still takes the documented
finite-size fallback on every representable input. [pcc:unverified]

### Prime-field reduction and total-work ledger

The outer ECDLP reduction has now been checked against the pinned Bochum v0.2
primary source at commit `1ee44e562b1b9a50ea339f3b8f81112b5a24b96f`;
the read PDF has SHA-256
`82e273629b437660607117d5e99f400141ed7aa78b25c6749b03651f42deaa11`.
The relevant chain is Theorem 4 and Lemmas 9--13.

For `b=ceil(log2(p))` and
`m=ceil((log2(b))^(1/4))`, put
`L=max(ceil(r^(1/m)),10m)`.  The random affine hashes give each fixed target
a decomposition with seed-averaged probability at least `2/5`.  Therefore
at least `1/4` of seeds cover at least `1/5` of targets.  For one such
seed, 20`(N+1)` independent targets collect `N+1` relations with probability
at least `3/4`.  Because decomposition and row-dependency selection are
deterministic functions of the seed and targets, the final coefficient `V`
remains uniform; `V!=0` with probability `1-1/r`.  The resulting exact
per-trial lower bound is

```text
3(r-1)/(16r) > 1/6.
```

The production Rust path matches the required information flow:
`solve` samples independent `u,v`, passes only
`R=[u]P+[v]Q` and the public bases to deterministic `Counter::witness`,
uses the first deterministic row dependency, retries on too few rows or
`V=0`, and replays the recovered scalar.  It enumerates each base exactly
by inverse hash and parity-selected square root, and gives a point appearing
in two slot bases two distinct matrix columns.  Its configured finite trial
cap returns a resource-limit error rather than a false answer; the theorem
schedule retries fresh trials and has expected trial count at most six.
[pcc:unverified]

The new native `tensor-reduction-audit` prices that schedule with exact
integers.  Its default Curve25519 field/subgroup row reports:

| item | exact or bit-size bound |
| --- | ---: |
| field/subgroup bits | 255 / 253 |
| theorem slots `m` | 2 |
| target membership mass `L` | 85070591730234615865843651857942052865 |
| safe columns using `s<=4p` | 5444517870735015415413993718908291383340 |
| expected prefix-contraction calls | 149 bits |
| conservative dense-elimination bit work | 412 bits |
| unit-constant relation-phase exponent surrogate | 392 |
| unit-constant linear-algebra exponent surrogate | 399 |

The last two rows deliberately omit the contraction theorem's hidden constants
and are not runtime estimates.  They show that the construction has no
practical claim at 255 bits even before those constants.

Asymptotically, one decomposition network has `O(mb)` edges, polynomial
typed description and degree `O(b^(3/4))).  Prefix self-reduction uses
`O(mb)` contractions per relation query.  The complete charged terms are

```text
factor-base construction          2^O(b/m + log b)
number of contraction calls       2^O(b/m + log b)
one contraction                   2^O(mb/sqrt(log b))
dense linear algebra              2^O(3b/m + log b)
target generation/recovery        polynomial per call.
```

With `m=ceil((log b)^(1/4))`, setup, relation finding, linear algebra, and
target recovery are all bounded by

```text
2^O(b/(log b)^(1/4)) = r^o(1)
```

for fixed cofactor and `log r=b+O(1)`.  This is a total expected-work
composition, not an online-only or free-oracle calculation.
[pcc:unverified]

The achievement remains conditional in two important senses.  The combined
Rust/source cost argument is a producer audit rather than an independent
refinement proof, and the Bochum reduction assumes the external tensor
contraction theorem.  The native typed encoders and 183-test suite exercise
the required information-flow and polynomial-description claims, but do not
kernel-check the whole asymptotic chain. [pcc:unverified]

## Primary references and local context

- Akshima et al., pinned Bochum v0.2, Theorem 4:
  <https://github.com/bochum-crypto/subexponential-ecdl/blob/1ee44e562b1b9a50ea339f3b8f81112b5a24b96f/subexponential-ecdl.pdf>
- OpenAI/math, pinned D.1/D.4 source:
  <https://github.com/openai/math/blob/42907c9e999cc00d6abe7a50bfc1023250edd1b9/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026/build/quantitative-contraction.tex>
- Existing lead assessment:
  `docs/leads/2026-11-17/subexponential-ecdlp-goal/REPORT.md`
- Independent-lemma and acceptance map:
  [`FORMALIZATION.md`](FORMALIZATION.md)
- Tapered recovery identity and precision obligation:
  [`HERMITE_IDENTITY.md`](HERMITE_IDENTITY.md)
- Mode-to-group packet factorization identity:
  [`GROUP_FACTORIZATION.md`](GROUP_FACTORIZATION.md)
- Symbolic versus live implementation boundary:
  [`IMPLEMENTATION_BOUNDARY.md`](IMPLEMENTATION_BOUNDARY.md)
- Pair-image degree gate:
  `research/curve25519_pair_image_gate_20261125/README.md`
