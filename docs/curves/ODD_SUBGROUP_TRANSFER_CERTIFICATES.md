# Odd-characteristic subgroup-transfer corpus

`odd-transfer-catalog` builds a deterministic, map-bound evidence corpus for
the odd-characteristic rows in the exact EC1/ICV1 cover graph. It retains every
odd map and every named EC1 binding. It does not rewrite the historical
`subgroup_transport: not_tested` fields in `cover-links.yaml`.

The typed binding, admission, and direct-prime replay logic is shared with
`curve-transfer-sweep` in
`src/prime_hyperelliptic/catalog_replay.rs`. The two binaries retain distinct
JSON projections: the catalog exports every odd graph row, while request/v3
records a bounded construction and its exact-registry named witnesses. Sharing
the arithmetic adapter is same-implementation consistency, not an independent
oracle.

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
| `unsupported_nonprime_named_subgroup_order` | The declared named-subgroup order is deterministically composite and therefore is not admitted as an exact-prime-order certificate. |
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

The live extension population contains 1,424 maps: 73 exact quadratic maps
and 1,351 maps of higher degree. It has 27 named extension bindings. Eleven are
quadratic and reach the supported named-subgroup status; the other 16 have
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
compiled into the executable. This is a curated closure, not an enumeration of
every transitive Rust module in the build.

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
CORPUS_SHA256=585651509164e4204b0558aa221cc6f7139bcece6c5f4d48de4a74eb20c51c08
CORPUS_BYTES=26139014
PRODUCER_COMMIT=13a26504db9a45f1e8763ceddbdbd619d70e0d01
PRODUCER_SOURCE_SHA256=6983dd662f6f3ba95bedc72c8b6f82bab14b33935ffb817ff71c282836d5bb9b
```

It retains 33,767 odd maps and 1,126 named-subgroup records. The maps split
into 32,313 direct prime-field, 30 normalized prime-field, 73 exact-basis
quadratic-extension, and 1,351 higher-extension rows. The exact named-record
partition is 850 supported, 259 unsupported without an accepted primality
certificate, 16 higher-extension unsupported, one invalid target
generator, and zero records in every other unsupported or arithmetic-failure
category, including zero records currently classified as nonprime declared
orders or kernel intersections. The supported set contains 839 prime-field
bindings and 11 quadratic bindings; it splits into 692 ordinary fibers and
158 ramified repeated-support fibers. All 22 normalized bindings remain
proof-gated.

External Draft 2020-12 schema validation passed. Canonical
same-implementation replay with both raw pins returns exit `1` and
`status=verified_named_subgroup_incomplete`; repository source replay returns
exit `0` after checking 33 ordered source blobs plus the recorded Lean artifact
against the producer tree. This is a curated transfer/replay source closure,
not the executable's complete transitive Rust compile closure. The newly
merged 1,091,144-byte resultant module is compiled through the bound
`src/cryptanalysis/mod.rs` export but is not itself one of those 33 paths; the
exact executable hash below identifies the built artifact. The saved Rust
compiler label remains
`caller_supplied_unverified`. The Lean record remains
`local_unsigned_unverified` and proves only its conditional abstract theorem;
neither replay supplies signed PCC standing or independent Jacobian evidence.
[pcc:unverified]

The exact local receipts are retained as
[`odd-transfer-catalog-canonical-replay-13a26504.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-13a26504.json)
and
[`odd-transfer-catalog-source-replay-13a26504.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-13a26504.json).
The canonical receipt is 2,644 bytes at SHA-256
`87dbce2ec555ee8535a1e9e96462572506440f4c603c46fe2bbba44c9a416a03`;
the source receipt is 798 bytes at SHA-256
`1cb3cc4be20fa6079b412a8a7a57c7d442ab6552be34f2cfac31dab0d40dabca`.

The immutable immediate same-inventory source-custody predecessor is producer
`f9f2d5662202b06314294602537b56c0908784f9`. Its 26,139,014-byte corpus has
SHA-256
`6ae9423ff92679c450bc4b27784a23934a346b546fe330112c1d612a4c3b9d1f`
and framed source digest
`60ae505e2da53b6d68301aaf4aa26721b241f8390864a65d200b4d3a8cba64c4`.
Its retained receipts are
[`odd-transfer-catalog-canonical-replay-f9f2d566.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-f9f2d566.json)
and
[`odd-transfer-catalog-source-replay-f9f2d566.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-f9f2d566.json),
at SHA-256
`ccd9a0b597451c6d7bf7358df812b8c07b16ef8fe82b157324ab174f9a355162`
and
`47c3d6b4cff683b3984ad589205970831717eeed6f60e9a9296fbf4b82eaae3f`.
Removing only the top-level `producer` object gives SHA-256
`36f91022007df3f7512203881e1d3009a33fa0ce1e11c9930d706409f760059f`,
and the complete records array gives
`f38509b9d91a74ffe8c1b2bcc8056240043583f193303d5396ba443bd1e9ec25`
for both f9 and current 13a. These matching hashes classify the final
transition as custody-only; they do not broaden any arithmetic or subgroup
claim.

An earlier same-inventory source-custody predecessor is producer
`16fc9335d83af76d0d3611bba772fd4e26f8fc81`. Its 26,139,014-byte corpus has
SHA-256
`912e79c5747acd7534a10c6977d9a2cba56613d0c2416fc3b432cf18aab1ef19`
and framed source digest
`4093d06303d78dc3395d33d65675a3eb409158cd05e12f8e512e6e17ca6cb756`.
Its retained canonical and source receipts are
[`odd-transfer-catalog-canonical-replay-16fc9335.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-16fc9335.json)
and
[`odd-transfer-catalog-source-replay-16fc9335.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-16fc9335.json),
at SHA-256
`4141e210fa562e46f353af52ff2c0c0adb104064670411c3df5042d9dcdd63db`
and
`83e22b75fdc0714952d1708a80f458da1b49140777f07016d545c9fb56d8f474`.
That producer's focused suite passed 13 of 14 tests. The sole failure compared
the correct 33,767/850 live partition with a stale 33,766/849 expectation; it
was not a transfer-arithmetic failure. Producer `f9f2d566` updates that
fail-closed fixture and source custody only. Removing the top-level `producer`
object makes the two corpora identical, including every record and membership
digest.

The immutable immediate inventory predecessor is producer
`0eba829f08dc2d1406f92de5e2d88cda33fc69c3`. Its 26,134,882-byte corpus has
SHA-256
`10d594c6eaa7f04a0657a27464974afd95deb9c92de298415e3e928d0c91219f`
and framed source digest
`4465277e1e45e1c14cbdfc9cfbe73dab17cd0c8c5cd5a460b8c967e1bfdf6f17`.
Its retained canonical and source receipts are
[`odd-transfer-catalog-canonical-replay-0eba829f.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-0eba829f.json)
and
[`odd-transfer-catalog-source-replay-0eba829f.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-0eba829f.json).
The current corpus adds exactly the restored S56 map and its supported named
binding; all 33,766 common map records are unchanged.

An older equal-inventory source-custody predecessor is producer
`bd05bbb38754412533065c87a0f0401b8bc24999`, whose 26,134,882-byte corpus has
SHA-256
`99c9b6230fe6cb7334d49a49558bbfb5a73c748166278c2ad7278530bfd2bb3c`
and framed source digest
`c28cce450b1bb22806d4abb2e9deae4e73e4bf77eb26ca875530ffe808940ffb`.
Its retained canonical and source receipts are
[`odd-transfer-catalog-canonical-replay-bd05bbb3.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-bd05bbb3.json)
and
[`odd-transfer-catalog-source-replay-bd05bbb3.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-bd05bbb3.json).
Deleting only the top-level `producer` object makes that corpus byte-for-byte
equal to the `0eba829f` predecessor population.

The older source-custody predecessor is producer
`216248adc2f097ec045323a65a0e5afa5157e19b`, whose 26,134,882-byte corpus has
SHA-256
`5f5a0fa59a9d16bb846bba41c81cc0f5a38aa2d6af3162a98944b1b60f8901f6`
and framed source digest
`78e5dde7af39d195508a399d032e383df6cfc45b5e5349b29850f460b59dc17a`.
Its retained canonical and source receipts are
[`odd-transfer-catalog-canonical-replay-216248ad.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-216248ad.json)
and
[`odd-transfer-catalog-source-replay-216248ad.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-216248ad.json).
The still earlier source-custody predecessor is producer
`7331422505ee752384d5a396d8535425915119e8`, whose 26,134,882-byte corpus
had SHA-256
`7c066a807ec0555a96c5fca13bd6d1336bbf08f8d141415dcd55864ea1c44ce1`
and framed source digest
`7c101bb25950af7281f4345e5a3f0a8ab5a5e72213dfc1115f475e761096bd87`.
Its retained canonical and source receipts are
[`odd-transfer-catalog-canonical-replay-73314225.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-73314225.json)
and
[`odd-transfer-catalog-source-replay-73314225.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-73314225.json),
at SHA-256
`c0b3be8f7d3fd3d22e721cde347eb20b3bb9b281139412f64202616fe9f3c4f2`
and
`3da1c189fef9a35a6394581e84fd674e79d8172a60179851bed16f6b4d7b9718`.
Canonical comparison after deleting only the top-level `producer` value
verified that its maps, bindings, witnesses, and dispositions are identical
across the `0eba829f`, `bd05bbb3`, `216248ad`, and `73314225` predecessor
custody layers. The current record is a one-map, one-supported-binding S56
inventory expansion and changes no common predecessor row. [pcc:unverified]

The older material-inventory predecessor remains immutable. Producer
`9500a033722e819c27e7fa55541225bb7070feb8`, with framed source digest
`e413040eee307d08744fbefb3ef7a705a12899aa59943abcbafb07bfddd7f4cc`,
emitted a 25,956,782-byte corpus at raw SHA-256
`5c03df41947a114a93ac5a1ca9b90dd3a2220d5861e3ad4c490885509d333254`.
It retained 33,697 maps and 1,084 named records with the 818/258/7/1
supported/proof-gated/higher-extension/invalid partition. Its retained
canonical and source receipts are
[`odd-transfer-catalog-canonical-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-9500a033.json)
and
[`odd-transfer-catalog-source-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-9500a033.json),
at SHA-256
`eb860cf6debd0e21e3d367f86ed7981bc2f3bc8df5b9613d8d9da19244e1f98e`
and
`e284830018bcd8b08fa7517c7426b93866db4b61eef70efa504f7702f0fda782`,
respectively. The current corpus is a material inventory expansion: it adds
70 maps and 42 named records, including nine additional higher-extension maps,
ten additional quadratic maps, and the restored S56 direct-prime row. It is
not semantically byte-identical to this predecessor after removing producer
metadata.
[pcc:unverified]

The older source-custody predecessor producer
`fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb`, with framed source digest
`427d025fa7767d41ea2869874cdb5c28288a868c2df9145002625fc17e866a78`,
emitted the same historical 25,956,782-byte semantic population at raw
SHA-256
`90817ceffb24c9ab1e55f2529196d6864e01c1cf2d468e5c47ad860572d54b2b`.
Its retained receipts are
[`odd-transfer-catalog-canonical-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-fcd3eb16.json)
and
[`odd-transfer-catalog-source-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-fcd3eb16.json).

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

The exact clean locally built Rust 1.98.0 release-profile
`odd-transfer-catalog` executable is 10,391,664 bytes at SHA-256
`0a20dd56c95c267553a7cba404cbcefd3c45e8e9a3b6d7e148be9dd7595162dd`.
It was built with `--no-default-features` from producer `13a26504`. This is a
local generation tool and artifact identity, not a published package, hosted
default-feature run, full-compile-closure receipt, or independent
implementation. Hosted default-feature replay remains an acceptance gate.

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
