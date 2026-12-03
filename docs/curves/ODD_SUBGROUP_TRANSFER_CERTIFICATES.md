# Odd-characteristic subgroup-transfer corpus

`odd-transfer-catalog` builds a deterministic, map-bound evidence corpus for
the odd-characteristic rows in the exact EC1/ICV1 cover graph. It retains every
odd map and every named EC1 binding. It does not rewrite the historical
`subgroup_transport: not_tested` fields in `cover-links.yaml`.

The supported arithmetic slice is deliberately narrow: a checked genus-two
quadratic pullback `pi(u,v)=(u^2+c,v)` targeting either a supported prime-field
model or a direct short-Weierstrass model over an admitted exact polynomial
basis of `GF(p^2)`, plus a named generator whose declared annihilator is itself
proved prime. For such a row the exporter checks:

- exact graph, model, field, generator, curve, cover, and map identity joins;
- generator membership and nonidentity;
- annihilation on the elliptic target and on its checked pullback;
- the typed identity `pi_* pi^*(G)=[2]G`;
- coprimality of the exact prime order with degree two; and
- recovery of `G` by multiplying the pushforward by `2^-1` modulo that order.

Prime-field rows outside the accepted deterministic primality-proof range,
exact-order subgroups whose trivial degree-two kernel intersection is not
certified by coprimality, quadratic bases outside the word-sized exact backend,
higher extension degrees, target models without a checked adapter, invalid
catalog data, and transfer-arithmetic failures have distinct statuses. An
unsupported proof range is not a failed generator, and a failed generator is
never silently downgraded to unsupported. The tracked successor corpus knows
the composed Montgomery and projective-Edwards backends. A normalized binding
outside the accepted field/order proof boundary remains proof-gated; adapter
availability does not supply missing field or order evidence.

| Record status | Meaning |
|---|---|
| `supported_on_named_generated_subgroup` | The concrete generator, exact prime order, pullback, pushforward, composition, and recovery checks passed. |
| `unsupported_without_primality_certificate` | The field or declared order is outside the accepted deterministic proof range. |
| `unsupported_kernel_intersection` | The declared prime order annihilates the nonidentity generator, but coprimality with degree two does not certify a trivial kernel intersection. |
| `unsupported_normalized_target_transfer_backend` | The target generator was preflighted, but its normalized target family has no checked projective transfer backend. |
| `unsupported_odd_extension_field_transfer_backend` | A quadratic catalog basis was identified, but its characteristic or modulus is outside the word-sized exact-basis backend. |
| `unsupported_odd_higher_extension_degree_transfer_backend` | The catalog-basis generator was preflighted, but induced extension-field maps are implemented only for degree two. |
| `failed_invalid_target_generator` | The encoded generator is malformed, noncanonical, the identity, or off the linked target. |
| `failed_invalid_named_subgroup_data` | A field/model/order binding or annihilation claim is invalid. |
| `failed_transfer_arithmetic` | A checked pullback, pushforward, composition, scalar action, or recovery operation failed. |

For an admitted quadratic row, the record binds the characteristic, degree,
ordered basis `(1,t)`, both low coefficients of the monic modulus, target and
source coefficients as `[c0,c1]` pairs, the map shift, and the named generator
without a basis change. It records balanced-class validity, generator and
pullback annihilation, `pi_*pi^*=[2]`, the degree-two coprimality result, and
degree-inverse recovery. These checks support only that named generated
subgroup; the existence of the cover alone is insufficient.

The live extension population contains 1,405 maps: 63 exact quadratic maps
and 1,342 maps of higher degree. It has nine named extension bindings. Two are
quadratic and reach the supported named-subgroup status; the other seven have
degree greater than two and remain explicitly unsupported. A failed search is
never emitted as proof that another cover or transfer does not exist.

## Export

The exporter accepts only a binary built with a canonical embedded commit and
an embedded clean-tree flag. For a source build, set
`CRYPTO_BUILD_GIT_COMMIT=<40-lowercase-hex-commit>` and
`CRYPTO_BUILD_GIT_DIRTY=false` when compiling. The requested
`--producer-commit` must exactly match the embedded value.

From the matching repository checkout or installed archive:

```sh
odd-transfer-catalog export \
  --registry docs/curves/registry.json \
  --cover-graph docs/curves/cover-links.yaml \
  --producer-commit "$GIT_COMMIT" \
  --rustc-version "$RUSTC_VERSION" \
  --output docs/curves/odd-subgroup-transfer-certificates.json
```

The producer commit and clean flag are compile-time values checked by the
exporter. `rustc-version` remains a caller-supplied, explicitly unverified
label. The corpus records the ordered source paths, each file's byte length
and SHA-256, and a framed aggregate digest covering the exact exporter,
graph-builder, transfer, arithmetic, schema, manifest, and lockfile sources
compiled into the executable.

The corpus separately hash-binds
`ChainedTransfer.injective_with_recovery` from `ChainTransfer.lean`, its
declared Lean toolchain, and its conditional scope. That proof record is
`local_unsigned_unverified`: it states a structural theorem under explicit
homomorphism, annihilator, Bezout, and norm hypotheses; it does not construct
or identify the concrete geometric maps.

Exit code `0` means every named subgroup record in that input population is
supported. Exit code `1` means a canonical corpus was written successfully but
one or more named records remain explicitly unsupported or failed. Exit code
`3` means generation, replay, or output failed; Clap retains its own argument
error exit. Consumers must inspect the structured status and must not use
`|| true` without checking it.

## Tracked canonical corpus

The checked-in corpus is
[`odd-subgroup-transfer-certificates.json`](odd-subgroup-transfer-certificates.json).
Its raw artifact pins are:

```text
CORPUS_SHA256=5c03df41947a114a93ac5a1ca9b90dd3a2220d5861e3ad4c490885509d333254
CORPUS_BYTES=25956782
PRODUCER_COMMIT=9500a033722e819c27e7fa55541225bb7070feb8
PRODUCER_SOURCE_SHA256=e413040eee307d08744fbefb3ef7a705a12899aa59943abcbafb07bfddd7f4cc
```

It retains 33,697 odd maps and 1,084 named-subgroup records. The maps split
into 32,262 direct prime-field, 30 normalized prime-field, 63 exact-basis
quadratic-extension, and 1,342 higher-extension rows. The exact named-record
partition is 818 supported, 258 unsupported without an accepted primality
certificate, seven higher-extension unsupported, one invalid target
generator, and zero records in every other unsupported or arithmetic-failure
category. The supported set contains 816 prime-field bindings and both
quadratic bindings; it splits into 666 ordinary fibers and 152 ramified
repeated-support fibers. All 22 normalized bindings remain proof-gated.

External Draft 2020-12 schema validation passed. Canonical
same-implementation replay with both raw pins returns exit `1` and
`status=verified_named_subgroup_incomplete`; repository source replay returns
exit `0` after checking 32 ordered source blobs plus the recorded Lean artifact
against the producer tree. The saved Rust compiler label remains
`caller_supplied_unverified`. The Lean record remains
`local_unsigned_unverified` and proves only its conditional abstract theorem;
neither replay supplies signed PCC standing or independent Jacobian evidence.
[pcc:unverified]

The exact local receipts are retained as
[`odd-transfer-catalog-canonical-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-9500a033.json)
and
[`odd-transfer-catalog-source-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-9500a033.json).
The canonical receipt is 2,641 bytes at SHA-256
`eb860cf6debd0e21e3d367f86ed7981bc2f3bc8df5b9613d8d9da19244e1f98e`;
the source receipt is 798 bytes at SHA-256
`e284830018bcd8b08fa7517c7426b93866db4b61eef70efa504f7702f0fda782`.

The immediate source-custody predecessor remains immutable. Producer
`fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb`, with framed source digest
`427d025fa7767d41ea2869874cdb5c28288a868c2df9145002625fc17e866a78`,
emitted the same 25,956,782-byte semantic population at raw SHA-256
`90817ceffb24c9ab1e55f2529196d6864e01c1cf2d468e5c47ad860572d54b2b`.
Its retained canonical and source receipts are
[`odd-transfer-catalog-canonical-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-fcd3eb16.json)
and
[`odd-transfer-catalog-source-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-fcd3eb16.json),
at SHA-256
`1aee743a25725b0374909346c2c6246910e15e076dcb4f09248355db969772f9`
and
`5889d3a64c7154f2ce0ef6dd6dec0f01ba2cb486b486fcaa7734bc47dcde0607`,
respectively. Relative to that predecessor, the current corpus changes only
producer/source-custody metadata; the maps, named records, certificates, and
818/258/7/1 disposition are byte-identical after removing `producer`.
[pcc:unverified]

The older metadata-only predecessor is preserved in repository history at
package head `801f034025306ef71ae13cb9356dd8584a1659c7`. With registry SHA-256
`2e927513f51802827ee918068a71462b86ef07601e8f236b987508b2eb2195f0`
and cover-graph SHA-256
`13273d6361fa6166cef3ef1690639e747e99a65674dba90bbfb4d4672039f348`,
its 25,956,782-byte corpus had SHA-256
`3bbf098df06ab8dc9d3604dbce0e1d629a47cb9b7a97889d92bb47df80ee7485`
and its 2,641-byte canonical receipt had SHA-256
`0979d85a5be31a62bcbe7d5178dace2b7d0537895f3eeff3bcc28b95a29f3076`.
Its 798-byte source receipt was byte-identical to the immediate predecessor at
SHA-256
`5889d3a64c7154f2ce0ef6dd6dec0f01ba2cb486b486fcaa7734bc47dcde0607`.
That historical metadata successor changed only the registry and cover-graph
input digests; it did not change the producer revision, framed source digest,
map population, named records, or disposition. [pcc:unverified]

The locally built Rust 1.98.1 `odd-transfer-catalog` executable is 25,468,240
bytes at SHA-256
`9bba5842f3dc9e2a09d6883f10241adc0be2e4090c274c7866b8a27be4a68a4a`.
It was built at the recorded clean producer with `--no-default-features` under
the local memory ceiling. These are local reproducibility records for the
checks described above, not a published package, hosted default-feature run,
or independent implementation. Hosted default-feature replay remains an
acceptance gate.

The prior 25,939,897-byte pre-quadratic corpus at SHA-256
`fc6c144a1dffde21c0a25186d6cfcd607c2028660ada7afbaba33bb4fb928728`,
producer `0ef48efe0ae9593e2420f3b3795e6b5530684606`, and partition
816/258/9/1 remains immutable historical evidence. The still earlier
17,879,352-byte pre-composition corpus at SHA-256
`7c60fc122c73abbe7b0df1413d24abbb064a9842bb35c2da8248d30c87f65670`,
producer `e0ae0fe5d09c0492a8b50600e88d0b9da68afef1`, and partition
675/233/22/9/1 is also preserved. Their replay receipts are not the current
replay target.

## Exact replay

```sh
odd-transfer-catalog verify \
  --input docs/curves/odd-subgroup-transfer-certificates.json \
  --registry docs/curves/registry.json \
  --cover-graph docs/curves/cover-links.yaml \
  --expected-sha256 "$CORPUS_SHA256" \
  --expected-bytes "$CORPUS_BYTES" \
  --output odd-subgroup-transfer-replay.json
```

Replay rebuilds the cover graph from the registry, regenerates the complete
corpus value, requires canonical pretty-JSON byte equality, and optionally
checks the raw hash and byte length. A valid replay of an incomplete corpus
again exits `1` and reports
`status=verified_named_subgroup_incomplete` with
`checks.all_named_subgroup_records_supported=false`.

This is canonical same-implementation replay. It does not by itself resolve
the recorded commit or compare source blobs with a Git tree.

## Repository source replay

When the repository containing the recorded producer commit is available:

```sh
odd-transfer-catalog verify-source \
  --input docs/curves/odd-subgroup-transfer-certificates.json \
  --repo-root . \
  --output odd-subgroup-transfer-source-replay.json
```

This command resolves the recorded commit, reads every ordered source blob and
the Lean artifact from that tree, checks the individual hashes and lengths,
and recomputes the framed source digest. It exits `0` only when those bindings
match. It does not execute Lean, provide signed PCC standing, independently
prove the curve geometry, or establish computational advantage. A standalone
archive without the recorded Git object can still perform canonical replay,
but cannot perform this repository-mode source check.

The schema is
[`odd-subgroup-transfer-certificates.schema.json`](odd-subgroup-transfer-certificates.schema.json).
Schema validity alone does not replay arithmetic, source digests, population
membership, or canonical bytes. The corpus schema does not validate the two
replay-receipt formats.

## Claim boundary

The corpus certifies only the named generated subgroups in records marked
supported. It is not catalog-wide independent Jacobian arithmetic, does not
resolve proof-gated, higher-extension, or other unsupported backends, and does
not establish
an index-calculus solver, target decomposition, key recovery, scaling result,
or computational advantage. A full Jacobian relation solver remains a
separate deliverable with its own relations, linear algebra, output checks,
failure accounting, memory, and total-runtime evidence.
