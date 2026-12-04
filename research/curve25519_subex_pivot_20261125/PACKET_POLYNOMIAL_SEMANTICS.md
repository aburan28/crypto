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

## Sources checked

The repository KB wrapper was unavailable because no `research-kb` executable
was installed. The checkpoint therefore followed the committed primary
implementation and formal interfaces: `factorization_certificate.rs`'s
`expected_entry`, `GROUP_FACTORIZATION.md`, `lean/GroupFactorization.lean`,
`lean/PacketPolynomialDataArtifact.lean`, and
`lean/ExtensionRingModel.lean`. Mathlib's `Finset.prod_fiberwise` supplied the
finite fiber decomposition used by the proof. This review led to reusing the
existing row-choice expansion and ring decoder while isolating, rather than
assuming, the concrete table equality. No novelty claim is made.
`[pcc:unverified]`
