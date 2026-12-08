# Bounded curve-transfer sweeps

`curve-transfer-sweep` enumerates the explicit same-field cover shapes that
the repository implements for one exact elliptic model. It is a construction
and evidence-inventory tool, not a discrete-log solver.

The `curve-transfer-sweep-request/v1` schema supports three integrated
families:

- `binary_cubic_pullback_v1`, the fixed genus-three degree-three cover in
  characteristic two;
- `prime_quadratic_pullback_v1`, the genus-two degree-two cover
  `x = u^2 + c`, swept over an explicitly bounded interval of prime-subfield
  shifts `c`. Geometry construction also retains a target-model normalization
  when the catalog supplies one. Prime-field targets use the checked direct,
  Montgomery, or projective-Edwards adapter selected by their exact model;
  recorded-basis quadratic extensions accept direct short-Weierstrass targets
  only;
- `prime_plane_quartic_picard_v1`, the degree-two quotient from the smooth
  non-hyperelliptic plane quartic

  \[
  C:V^4=X^3Z+aXZ^3+bZ^4
  \longrightarrow E:Y_E^2Z_E=X_E^3+aX_EZ_E^2+bZ_E^3.
  \]

  Off the unique source point at infinity the displayed projective tuple is
  `[X*Z:V^2:Z^2]`. That tuple is `[0:0:0]` at `[1:0:0]`; the constructor does
  not pretend it is an everywhere-defined formula. Instead it records and
  checks the unique chartwise extension to the elliptic point at infinity,
  with ramification index two. The family binds the existing canonical plane-
  quartic Picard backend to typed pullback, deck, norm, rational-source-point
  pushforward, and exact-provenance composition operations.

The additive `curve-transfer-sweep-request/v2` schema retains those exact v1
requests and adds:

- `prime_rational_quadratic_pullback_genus3_v1`, the degree-two rational map
  from the monic odd-degree genus-three source

  \[
  H_\gamma:v^2=u\big((u^2+\gamma)^3+a u^2(u^2+\gamma)+b u^3\big)
  \longrightarrow E:y^2=x^3+ax+b,
  \qquad
  (u,v)\longmapsto\left((u^2+\gamma)/u,v/u^2\right),
  \]

  swept over an explicit inclusive interval of canonical prime-field
  representatives for `gamma`. Every parameter is retained as an accepted
  candidate or a structured rejected attempt; `gamma=0` is retained and
  rejected rather than skipped. The typed constructor checks the target
  discriminant, source squarefreeness, genus, and the cleared-denominator
  equation identity. Degree two, odd-characteristic separability, and the
  fiber behavior at `u=0` and infinity are recorded as family theorems/local
  valuation witnesses derived from that checked shape, not as independently
  executed runtime-map verification.

It does not search arbitrary rational functions, unimplemented Xarles
families, isogenies, correspondences, arbitrary non-hyperelliptic curves
beyond the fixed plane-quartic shape, or all curves of a genus. Each integrated
family is one fixed construction shape, not a search over rational functions.
“Exhaustive” in an output means only every parameter point in the declared
finite family and shift/gamma bounds was checked. Zero candidates means no
candidate passed the family checker in that search space; it is not evidence
that no cover exists.

## Capability inventory

The machine-readable inventory distinguishes integrated sweep requests from
other bounded constructors and searches in the repository:

```sh
curve-transfer-sweep capabilities --output capabilities.json
```

The `curve-transfer-sweep-capabilities/v1` result contains eight rows. The
integrated inventory contains `binary_cubic_pullback_v1`,
`prime_quadratic_pullback_v1`, and
`prime_rational_quadratic_pullback_genus3_v1`, and
`prime_plane_quartic_picard_v1`; the rational hyperelliptic genus-three family
requires a v2 request. The other four rows are routing records:

- the bounded genus-two bielliptic atlas and chained-transfer backend;
- the legacy selected-instance `nist_genus3_hyperelliptic_cover_v1`
  constructor, retained as a separate specialized-tool capability;
- the genus-three non-hyperelliptic plane-quartic diagnostic; and
- the bounded small-`F_2` characteristic-polynomial factor search.

The integrated genus-three row explicitly reports
`induced_maps=legacy_bounded_nonexceptional_point_class_pullback_not_bound_to_typed_sweep_candidates`;
the legacy row remains the only routing record for that toy pullback. The
integrated provider accepts direct short-Weierstrass targets only, with
characteristic `p>3` under the deterministic `u64` or `psi13` primality-proof
gate. Its gamma bounds are `u32` values, and the global hard attempt ceiling is
100,000. These limits are repeated in the capability row's `parameter_box`
and `admission_gate` objects rather than existing only in prose.

The older diagnostic quartic row explicitly reports an elliptic norm
projection without a full quartic Jacobian group. It remains distinct from the
new integrated plane-quartic Picard row. The small-`F_2` row is a candidate
filter and constructs no induced map. Neither diagnostic row is promoted to an
implemented transfer or solver. The inventory also records that an empty
bounded search is not a nonexistence proof.

## Sweep

Build or install the standalone executable, then provide a strict request:

```json
{
  "schema": "curve-transfer-sweep-request/v1",
  "selector": {
    "kind": "icv1",
    "value": "icv1-f2m7-t13-616700dd"
  },
  "families": ["binary_cubic_pullback_v1"],
  "bounds": {
    "prime_shift_start": 0,
    "prime_shift_end": 3,
    "max_attempts": 4,
    "max_field_bits": 256,
    "max_genus": 5,
    "max_degree": 5
  }
}
```

```sh
curve-transfer-sweep sweep \
  --request request.json \
  --registry docs/curves/registry.json \
  --output sweep.json
```

Selectors are a full ICV1 identity or ICV1 slug (`kind: icv1`), an exact EC1
alias (`kind: ec1`), or an exact model object (`kind: model`). EC1 and ICV1
must resolve to exactly one registry row. An exact model may be unregistered;
the result then says so and does not invent EC1/ICV1 links.

Every candidate retains:

- exact target and source coefficients;
- field of definition, map formula, degree, the polynomial families' HC1/CV1
  content identities or the rational and plane-quartic families'
  sweep-internal source/map records, and the replayable construction
  certificate;
- separate statuses for construction, geometry, Jacobian arithmetic,
  arbitrary-class pushforward, subgroup transfer, solver evidence, and DLP
  advantage;
- the exact EC1 subgroup obligations when registry representations exist.

The current odd-characteristic cover has two rational points at infinity. The
separate balanced backends handle monic split sextics over deterministically
proved prime fields and over exact word-sized `GF(p^2)` polynomial bases, but
this sweeper does not replay group operations. For a supported candidate it
instantiates the relevant runtime transfer object, compares its source sextic
with the family certificate, and records that arbitrary-class operations and
composition identities are implemented but not replayed by the sweep. The
normalized prime-field paths preserve their original coordinate models. The
quadratic-extension path preserves the recorded ordered basis and accepts only
direct short-Weierstrass targets. Extension degree greater than two, a
quadratic characteristic or modulus outside the word-sized backend, and a
prime without an accepted deterministic proof remain explicitly unsupported.
A geometric cover candidate is not promoted to subgroup transfer or solver
evidence. For a Montgomery target outside the proof boundary, the primary
disposition is `unsupported_without_primality_certificate`; a normalized
target without its required typed adapter retains
`unsupported_normalized_target_transfer_backend`. Source balanced arithmetic
alone never promotes either case.
[pcc:unverified]

The command rejects a search whose parameter count exceeds `max_attempts`;
it never returns a silently truncated prefix. Incompatible families and
invalid parameter points remain in `attempts` with structured dispositions.
For the parameterized genus-three provider, every declared gamma is counted
and retained even when the target model/field is incompatible; incompatibility
does not collapse the interval to one family-level attempt. The summary field
`incompatible_families` counts distinct incompatible requested families, not
attempt rows: one incompatible family with three gamma values has three
attempts but `incompatible_families=1`.

For the genus-three rational family, both `gamma_start` and `gamma_end` are
required in `bounds`, and only in a v2 request. They are inclusive and must be
present together, with `gamma_end` strictly smaller than the prime
characteristic. Both bounds use the JSON `u32` range. The complete declared
search, across all requested families, must fit `max_attempts`, whose hard
ceiling is 100,000. A v1 request rejects the new family and either gamma field;
a v2 request rejects a half-specified interval or gamma bounds that are unused
by its selected families. For example:

```json
{
  "schema": "curve-transfer-sweep-request/v2",
  "selector": {
    "kind": "model",
    "value": {
      "v": "1",
      "form": "y^2=x^3+a*x+b",
      "p": "5",
      "field": "fp-5",
      "a": "1",
      "b": "1"
    }
  },
  "families": ["prime_rational_quadratic_pullback_genus3_v1"],
  "bounds": {
    "prime_shift_start": 0,
    "prime_shift_end": 0,
    "gamma_start": 1,
    "gamma_end": 4,
    "max_attempts": 4,
    "max_field_bits": 3,
    "max_genus": 3,
    "max_degree": 2
  }
}
```

An accepted genus-three candidate reports checked construction, smoothness,
genus, and equation identity. It separately labels degree, separability, and
infinity behavior as
`theorem_derived_degree_2_from_checked_family_witness`,
`theorem_derived_separable_in_admitted_odd_characteristic`, and
`theorem_derived_from_checked_family_witness`, respectively. These are derived
from the checked family witnesses/local valuations. The existing one-infinity
genus-three Jacobian backend is recorded as available but is not replayed by
the sweep. No typed pullback is bound to the candidate:
`point_class_pullback=legacy_bounded_backend_not_bound_to_this_typed_candidate`.
The older bounded u64 toy pullback remains a separate legacy specialized-tool
capability and supplies no inferred support here.
Arbitrary-class pushforward, composition identities, subgroup transfer,
solver evidence, and DLP advantage remain explicitly unsupported or
unverified. In particular, this integration does not validate the nested
sweep-internal records as HC1/CV1 or another catalog schema, does not promote
the family into `cover-links.yaml`, and does not turn the older plane-quartic
norm projection into full Picard/Jacobian arithmetic.
[pcc:unverified]

### Plane-quartic Picard family

The plane-quartic family has no search parameter: one requested family means
one retained attempt. It accepts only a direct short-Weierstrass target over a
prime admitted by the deterministic gate, `3 < p < 2^31`, with canonical
coefficients in that field. Binary
fields, extension fields, normalized Montgomery or Edwards targets, and primes
outside the bounded proof backend receive structured unsupported family
attempts. Composite or noncanonical model inputs fail target validation;
singular direct targets produce a rejected-invalid-candidate attempt. A request
must allow genus at least three, degree at least two, and one attempt. For
example:

```json
{
  "schema": "curve-transfer-sweep-request/v1",
  "selector": {
    "kind": "model",
    "value": {
      "v": "1",
      "form": "y^2=x^3+a*x+b",
      "p": "5",
      "field": "fp-5",
      "a": "0",
      "b": "1"
    }
  },
  "families": ["prime_plane_quartic_picard_v1"],
  "bounds": {
    "prime_shift_start": 0,
    "prime_shift_end": 0,
    "max_attempts": 1,
    "max_field_bits": 3,
    "max_genus": 3,
    "max_degree": 2
  }
}
```

An accepted candidate retains content-addressed sweep-internal source, Picard,
and map records; exact links to any resolved EC1/ICV1 target; raw SHA-256
bindings for the adapter and Picard implementation modules; and distinct
statuses for existence, construction, geometry, map behavior, arithmetic,
transfer, subgroup replay, solver evidence, and advantage. These records are
explicitly not HC1/CV1 records: those schemas describe hyperelliptic sources,
whereas this source is a smooth non-hyperelliptic plane quartic.

The runtime supports canonical Picard-class validity, reduction through the
backend representation, equality, addition, negation, subtraction, and scalar
multiplication. Pullback covers split, nonsplit, ramified, and infinity fibres;
the deck involution and norm/anti-norm combinations are exact class operations.
Pushforward is intentionally domain-restricted: it is implemented for rational
source-point classes and for classes that retain exact pullback provenance.
Decoding an arbitrary canonical Picard class into divisor support is not yet
implemented, so arbitrary-class pushforward returns the structured
`divisor_support_decoder_not_implemented` result rather than inferring a map.

For a registry representation exactly bound to the direct target model, with a
canonical affine generator and an exact odd order inside the Hasse bound, the
sweep can replay target and image annihilation, nonzero exact-order pullback,
and `pi_* pi^* = [2]` on that generator. The composition check uses retained
provenance; it is not an independent divisor-map replay. This is per-record
evidence only; missing, mismatched, or malformed data stays unsupported. The
production-independent plane-quartic divisor-map oracle remains an open
obligation. The family does not establish catalog-wide subgroup preservation,
a relation solver, index calculus, scaling behavior, or a DLP advantage.

## Replay

Verification uses the saved request and supplied registry to regenerate the
complete result and require exact JSON-value equality:

```sh
curve-transfer-sweep verify \
  --input sweep.json \
  --registry docs/curves/registry.json \
  --output verification.json
```

A changed registry, coefficient, bound, attempt disposition, certificate, or
status makes replay fail. A matching replay reports the SHA-256 of the compact
JSON result value and its candidate count; it does not add an independent
arithmetic implementation or establish a computational advantage.

A separate production-independent oracle now checks one composed Montgomery
fixture over `F_7`: original parameters `A=3`, `B=2`, shift `c=1`; short model
`y^2=x^3+3x+1`; and source `v^2=u^6+3u^4+6u^2+5`. It independently obtains
`N1=14`, `N2=58`, `#Jac=120`, and `#E=12`, and exhausts 14,400 source sums,
1,728,000 associativity triples, both induced maps, both compositions, 2,608
principal zero divisors, 21 irreducible-quadratic classes, 12 repeated-support
classes, 1,989 shared-support pairs, and 1,989 conjugate-support pairs before
production comparison. That exact-fixture evidence is not generated by a
sweep and does not extend the sweep family, establish catalog-wide support, or
promote any live binding. [pcc:unverified]

A second independent oracle checks exact-basis quadratic arithmetic and maps.
Its `GF(25)` fixture exhausts all 441 classes and 194,481 ordered production
sums. Its `GF(49)` default test checks all 1,443 classes, maps, certificates,
and a deterministic 96-column production-addition slice; the complete
2,082,249-pair comparison is a focused ignored release test. This oracle is
not generated by the sweeper and does not promote the 63 live quadratic maps
or two named bindings by inference. [pcc:unverified]

Catalog-wide odd-map disposition is recorded separately in the canonical
`odd-transfer-catalog` corpus, not inferred from a sweep result. The current
25,956,782-byte artifact at SHA-256
`5c03df41947a114a93ac5a1ca9b90dd3a2220d5861e3ad4c490885509d333254`
retains 33,697 maps and 1,084 named bindings: 818 supported, 258 proof-gated,
seven higher-extension unsupported, and one invalid generator. For producer
`9500a033722e819c27e7fa55541225bb7070feb8`, with framed source digest
`e413040eee307d08744fbefb3ef7a705a12899aa59943abcbafb07bfddd7f4cc`,
exact canonical same-implementation verification returns the expected
incomplete-corpus exit `1`, while the 32-file-plus-proof Git-tree source replay
exits `0`. The saved receipts are
[`odd-transfer-catalog-canonical-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-9500a033.json)
at SHA-256
`eb860cf6debd0e21e3d367f86ed7981bc2f3bc8df5b9613d8d9da19244e1f98e`
and
[`odd-transfer-catalog-source-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-9500a033.json)
at SHA-256
`e284830018bcd8b08fa7517c7426b93866db4b61eef70efa504f7702f0fda782`.
The local producer used `--no-default-features`; hosted default-feature replay
remains pending. Neither replay turns this bounded family sweeper into a
complete cover search, independent catalog-wide Jacobian oracle, relation
solver, or advantage result.
[pcc:unverified]

The immutable immediate source-custody predecessor is producer
`fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb`, source digest
`427d025fa7767d41ea2869874cdb5c28288a868c2df9145002625fc17e866a78`,
and corpus SHA-256
`90817ceffb24c9ab1e55f2529196d6864e01c1cf2d468e5c47ad860572d54b2b`.
After removing producer metadata, its corpus is byte-identical to the current
one; no map inventory, certificate, arithmetic disposition, subgroup claim,
solver result, or advantage claim changed.

The prior 25,939,897-byte `fc6c144…` pre-quadratic corpus and earlier
17,879,352-byte `7c60fc…` corpus remain immutable historical evidence.

Exit code `0` is a successful sweep or replay. Invalid input, an unresolved or
ambiguous identity, an over-budget finite search, and replay disagreement use
exit code `3`. Output-write failure uses exit code `1`.
