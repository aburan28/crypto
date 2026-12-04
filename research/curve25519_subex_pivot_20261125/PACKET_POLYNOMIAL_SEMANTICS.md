# Packet-polynomial semantics checkpoint

Status: formal semantic target and row-choice coefficient theorem.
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

`PacketPolynomialDataBundle.TableSemantics` is the remaining equality target:
for every canonical table and mask, `artifactClaimedEntry` must equal
`artifactExpectedEntry`. The module specializes the coefficient theorem to
the concrete imported row and incoming-mode fibers, but it deliberately does
not assert `TableSemantics` from shape validity alone.

The next checkpoint should replay the native finite loops and extension-ring
operations against these definitions, first on the bounded certificate fixture
and then generically. Child-tensor semantics, arbitrary recursive histories,
the external contraction theorem, and an unconditional cube-root/Curve25519
attack remain open. `[pcc:unverified]`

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

The next step is to generalize the now-executed mixed-radix assignment/count
loop to arbitrary bounded row and active-mode arrays, then import the
conditional three-edge certificate projection and compare every claimed table
coordinate with that replay. `[pcc:unverified]`

The conditional projection import is now concrete. The native release test
regenerates both a 463-field CSV and the exact Lean source literal from the
three-edge certificate and compares their bytes with the committed fixtures.
`PacketTableNativeWitness.lean` exposes that source-bound field list without a
second parser, and the checked joint Lean importer accepts it as a valid
`PacketPolynomialDataBundle` with degree four, precision five, two packets,
two modes, and eight weight entries. This closes fixture custody and bundle
shape/alignment; evaluating its tables remains the open semantic step.
`[pcc:unverified]`

`PacketTableCoordinateReplay.lean` now performs that complete finite
comparison. It derives the raw row, column, incoming-mode, and outgoing-mode
fibers from the imported bundle; replays sparse lookups, mask-selected local
terms, mixed-radix assignment products, exact multiplicity filtering, and
outgoing powers; and kernel-computes equality with every claimed retained
coordinate over every canonical table and mask. `[pcc:unverified]`

The decoder bridge now covers finite natural sums and products, embedded
scalars, packet weights, sparse mode rows and columns, affine local terms,
signed incoming coefficients, outgoing forms and powers, the complete
outgoing monomial, and claimed entries. The complete expected-entry decoder
therefore isolates one remaining term: equality of the mixed-radix raw row
coefficient with `packetRowCoefficient` over the typed row and incoming-mode
fibers. The quotient-ring equality is intentionally not discharged by a
trusted native evaluator or inferred from the Boolean result alone.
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
