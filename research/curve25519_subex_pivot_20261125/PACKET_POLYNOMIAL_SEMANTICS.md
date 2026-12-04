# Packet-polynomial semantics checkpoint

Status: conditional native fixture `TableSemantics` proved through executable
coordinate replay and typed row-selection reindexing.
`[pcc:unverified]`

`lean/PacketPolynomialSemantics.lean` makes the packet-table equality boundary
fully explicit. It does not assume that the imported value is correct.

The generic theorem splits every row choice into a coefficient factor and a
source-form factor. A finite fiberwise product proves that the latter is the
source monomial whose exponents are the exact mode-selection multiplicities.
The full packet row product is therefore the sum, over all bounded exponent
vectors, of an explicit row-choice coefficient times its source monomial.
This is the algebraic normal form used by the native `expected_entry` loop.
`[pcc:unverified]`

The artifact specialization defines:

- row and column types as the exact group/packet incidence fibers imported in
  native row-before-column order;
- incoming and outgoing mode types from the imported mode headers;
- tuple exponents from the imported flattened coefficient-tuple array;
- packet-weight matrix offsets from the authenticated packet lengths;
- extension-ring decoding for weights, sparse mode rows, column scalars, and
  claimed table values;
- the exact mask-selected affine local row term and signed incoming
  coefficient;
- the outgoing selected column form; and
- `artifactExpectedEntry`, the row-choice coefficient multiplied by all
  outgoing source-form powers.

`PacketPolynomialDataBundle.TableSemantics` is the exact equality target: for
every canonical table and mask, `artifactClaimedEntry` must equal
`artifactExpectedEntry`. The semantics module specializes the coefficient
theorem to the concrete imported row and incoming-mode fibers without
asserting equality from shape validity alone. The separate coordinate replay
module now proves this proposition for the imported conditional fixture.

Child-tensor semantics, arbitrary recursive histories, the external
contraction theorem, and an unconditional cube-root/Curve25519 attack remain
open. `[pcc:unverified]`

`lean/PacketChildTableSemantics.lean` now composes this equality with the
typed packet/group child-family factorization. It derives the incidence bundle
from the packet fixture's embedded group and owner arrays, rewrites every
range-checked claimed packet entry to `artifactExpectedEntry`, and factors the
complete global assignment sum into independent group sums. The conditional
fixture is a direct specialization with a concrete adapter. `[pcc:unverified]`

The generic composition takes one explicit `PacketChildTableCoordinates`
value. Its contract requires table and mask bounds, shared tuple plus
group/packet key alignment, a typed equivalence between endpoint incidences
and ordered records, exact endpoint codes, and bit-for-bit mask selection. For
the conditional fixture, `conditionalPacketChildTableCoordinates` now computes
the tuple-zero table as `2*group+packet`, gives the exact six-incidence record
permutation, and encodes selected native record positions into the mask.
Transparent finite proofs discharge every field, so
`conditionalPacketBundle_childFamilyFactorization` no longer takes a coordinate
adapter premise. The theorem also no longer takes an arbitrary `oldTerm`:
`RetainedTensorData` supplies a finite retained-vertex family, a joint port type
for every vertex, a dependent vertex/port equivalence with the complete group
incidence fiber, and the actual entry tables. The old term is definitionally
the product of those vertex entries on restricted assignments. For the
conditional fixture, `retained_tensor_certificate` now serializes the
canonical `PredicateProgram` bytes for all six unary sources together with
their tables at creation precision three and coordinate lifts to precision
five. A separate finite-program parser checks constant/not/and/or plus
less-than-bit and integer-add-bit operations, one-bit arithmetic word shape,
exact port coverage and all assignment results. The six live tensors cycle
through callback-free constant, comparison and addition programs for
`port = true`, yielding nonconstant tables `[0,1]`; the forced packet-recursion
control also consumes comparison and addition programs. The 1,003-field joint
native witness contains the unchanged 463-field packet prefix and a 537-field
retained suffix including 364 program bytes. `RetainedTensorArtifact.lean`
checks the exact bytes, offsets and finite program semantics before constructing
`conditionalRetainedTensorData`, so the specialized theorem has no
retained-data parameter. Fourier/product-carry operations and arbitrary
recursive-history import remain open.
`[pcc:unverified]`

`lean/PacketTableNativeReplay.lean` now closes the arithmetic sublayer of that
checkpoint. It defines executable natural-coordinate zero, one, modular add,
modular subtract, source-shaped multiply, and power operations. Kernel-checked
theorems prove that power-basis decoding maps each operation to the matching
operation in the quotient ring. A degree-two, precision-three, two-row fixture
then executes all four base-two mixed-radix row assignments, accepts exactly
assignment integers `[1,2]` whose incoming-mode count is one, and multiplies a
distinct outgoing form at exponent two. The direct loop equals the closed
two-row coefficient formula coordinate-for-coordinate; its retained
coordinates compute exactly to `[6,7]`, remain canonical modulo eight, and
decode to the formal expected-entry expression. This fixture checks the
arithmetic and bounded assignment/count loop, not the imported conditional
certificate or `TableSemantics`. `[pcc:unverified]`

This bounded control is retained as the small arithmetic regression underneath
the generalized conditional-fixture replay. `[pcc:unverified]`

The conditional projection import is now concrete. The native release test
regenerates both a 463-field CSV and the exact Lean source literal from the
three-edge certificate and compares their bytes with the committed fixtures.
`PacketTableNativeWitness.lean` exposes that source-bound field list without a
second parser, and the checked joint Lean importer accepts it as a valid
`PacketPolynomialDataBundle` with degree four, precision five, two packets,
two modes, and eight weight entries. This closes fixture custody and bundle
shape/alignment; the coordinate replay below evaluates and proves its tables.
`[pcc:unverified]`

`PacketTableCoordinateReplay.lean` now performs that complete finite
comparison. It derives the raw row, column, incoming-mode, and outgoing-mode
fibers from the imported bundle; replays sparse lookups, mask-selected local
terms, mixed-radix assignment products, exact multiplicity filtering, and
outgoing powers; and kernel-computes equality with every claimed retained
coordinate over every canonical table and mask. `[pcc:unverified]`

The decoder bridge covers finite natural sums and products, embedded scalars,
packet weights, sparse mode rows and columns, affine local terms, signed
incoming coefficients, outgoing forms and powers, the complete outgoing
monomial, and claimed entries. An explicit least-significant-digit-first
equivalence transports each bounded counter value to one typed choice per
row. It proves that native filtered digit counts equal
`selectionMultiplicity`, that the Boolean assignment filter is the typed
exponent predicate, and that native choice products and the complete
assignment sum decode to `packetRowCoefficient`. Composing those theorems with
the executable coordinate certificate yields
`conditionalPacketBundle_tableSemantics`. No trusted native evaluator is used
to discharge the quotient-ring equality.
`[pcc:unverified]`

## Sources checked

The repository KB wrapper was unavailable because no `research-kb` executable
was installed. The checkpoint therefore followed the committed primary
implementation and formal interfaces: `factorization_certificate.rs`'s
`expected_entry`, `GROUP_FACTORIZATION.md`, `lean/GroupFactorization.lean`,
`lean/PacketPolynomialDataArtifact.lean`, and
`lean/ExtensionRingModel.lean`. The continuation also checked the conditional
three-edge producer fixture in
`crates/hashed-ecdl-tensor/src/contraction/factorization_certificate.rs` and the
packet key/value projection contract. Mathlib's `Finset.prod_fiberwise`
supplied the finite fiber decomposition used by the coefficient proof, while
the existing natural convolution/reduction replay supplied multiplication for
the new arithmetic layer. This review led to reusing the existing row-choice
expansion and ring decoder while isolating, rather than assuming, the concrete
table equality. No novelty claim is made.
`[pcc:unverified]`
