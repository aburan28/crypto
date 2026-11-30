# Bounded curve-transfer sweeps

`curve-transfer-sweep` enumerates the explicit same-field cover shapes that
the repository implements for one exact elliptic model. It is a construction
and evidence-inventory tool, not a discrete-log solver.

The request schema supports two integrated families:

- `binary_cubic_pullback_v1`, the fixed genus-three degree-three cover in
  characteristic two;
- `prime_quadratic_pullback_v1`, the genus-two degree-two cover
  `x = u^2 + c`, swept over an explicitly bounded interval of prime-subfield
  shifts `c`. Geometry construction also retains a target-model normalization
  when the catalog supplies one. Prime-field targets use the checked direct,
  Montgomery, or projective-Edwards adapter selected by their exact model;
  recorded-basis quadratic extensions accept direct short-Weierstrass targets
  only.

It does not search arbitrary rational functions, unimplemented Xarles
families, isogenies, correspondences, non-hyperelliptic curves, or all curves
of a genus. “Exhaustive” in an output means only every parameter point in the
declared finite family/shift bounds was checked. Zero candidates means no
candidate passed the family checker in that search space; it is not evidence
that no cover exists.

## Capability inventory

The machine-readable inventory distinguishes integrated sweep requests from
other bounded constructors and searches in the repository:

```sh
curve-transfer-sweep capabilities --output capabilities.json
```

The `curve-transfer-sweep-capabilities/v1` result contains six rows. Only
`binary_cubic_pullback_v1` and `prime_quadratic_pullback_v1` are accepted by
the `sweep` request schema. The other four rows are routing records:

- the bounded genus-two bielliptic atlas and chained-transfer backend;
- the selected genus-three hyperelliptic constructor;
- the genus-three non-hyperelliptic plane-quartic diagnostic; and
- the bounded small-`F_2` characteristic-polynomial factor search.

The quartic row explicitly reports an elliptic norm projection without a full
quartic Jacobian group. The small-`F_2` row is a candidate filter and constructs
no induced map. Neither is promoted to an implemented transfer or solver. The
inventory also records that an empty bounded search is not a nonexistence
proof.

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
- field of definition, map formula, degree, HC1/CV1 content identities, and
  the replayable construction certificate;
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
`odd-transfer-catalog` corpus, not inferred from a sweep result. The currently
tracked 17,879,292-byte artifact (SHA-256
`1ecfabcdaecc3e00d78ab2ce7eebeb94607e1c2c224f261fb5718a4f53b65268`)
is immutable pre-quadratic-backend evidence for 22,243 odd maps and 940 named
bindings; it must not be cited as evidence for the new lane. A regenerated
successor is expected to retain 33,697 maps and 1,084 named bindings, with 818
supported, 258 proof-gated, seven higher-extension unsupported, and one invalid
generator. Those counts require byte-exact corpus and source replay before
promotion. Neither replay turns this bounded family sweeper into a complete
cover search, independent catalog-wide Jacobian oracle, relation solver, or
advantage result.
[pcc:unverified]

The earlier 17,879,352-byte `7c60fc…` corpus with partition 675/233/22/9/1
remains immutable historical evidence.

Exit code `0` is a successful sweep or replay. Invalid input, an unresolved or
ambiguous identity, an over-budget finite search, and replay disagreement use
exit code `3`. Output-write failure uses exit code `1`.
