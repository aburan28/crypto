# Hyperelliptic cover infrastructure

`hyperelliptic-cover` is a bounded, certificate-oriented command-line tool.
It constructs and verifies the repository's two explicit cover families and
runs checked Jacobian arithmetic only when the infinity configuration matches
an implemented representation. It is not an index-calculus or key-recovery
solver. [pcc:unverified]

The additive catalog/evidence schema is
[`hyperelliptic-infrastructure.schema.json`](hyperelliptic-infrastructure.schema.json).
That schema records EC1/ICV1 identity, source curves, Jacobian contexts,
morphisms, induced maps, evidence, and unsupported cases. It is not the CLI
request schema. The CLI wire contract is specified below.

## Standalone invocation and release status

After unpacking a release artifact that contains this revision, invoke the
executable directly:

```text
./hyperelliptic-cover --help
```

A local release build has the equivalent path:

```text
./target/release/hyperelliptic-cover --help
```

Users of a packaged artifact do not need `cargo run`. The seven command shapes
are:

```text
./hyperelliptic-cover construct --input MODEL.json [--output RESPONSE.json]
./hyperelliptic-cover verify --input VERIFY.json [--output RESPONSE.json]
./hyperelliptic-cover arithmetic --input OPERATION.json [--output RESPONSE.json]
./hyperelliptic-cover transfer --input TRANSFER.json [--output RESPONSE.json]
./hyperelliptic-cover catalog-export --registry REGISTRY.json [--output covers.json]
./hyperelliptic-cover transfer-catalog-export --registry REGISTRY.json \
  --cover-graph cover-links.yaml --traits traits.json \
  --producer-commit COMMIT --rustc-version VERSION \
  [--output binary-transfer-certificates.json]
./hyperelliptic-cover transfer-catalog-verify --input CORPUS.json \
  --registry REGISTRY.json --cover-graph cover-links.yaml --traits traits.json \
  [--output RESPONSE.json]
```

The source capabilities documented here are active-branch work. Release run
`44605953074`, Rust GNU job `135849755976`, built and smoke-tested the
implementation-equivalent `3f4706b2…` executables and replayed the binary and
odd catalogs from the installed staging layout before uploading artifact
`14572815365`. Later commits through `d8df2130…` change curve-CI/evidence
scope, not the packaged Rust executable source. The aggregate release was
cancelled, the post-run receipt was not inside the archive, and independent
download remains proxy-blocked. Stable publication, an exact-current-head
build, extracted independent package replay, and direct independent replay of
the complete live registry remain open release obligations. Do not attribute
current commands to the older retention-bound `74752a1e` archive.

At the 2026-11-18 source snapshot, the regenerated geometry graph covers all
22,417 registry models with 22,417 maps and 22,415 distinct cover models. Its
1,090 EC1 links are identity records, not subgroup certificates. The dated
15,791-map transfer assessment remains bound to its historical catalog commit;
it is not silently relabelled as live-package evidence.

For the first four commands, `--input -` reads standard input. Omitting
`--output` writes JSON to standard output. Successful `catalog-export` writes
the existing deterministic `curve-covers/v1` catalog shape; it does not
silently claim enriched Jacobian or transfer evidence. `--registry` is always
required because the executable does not embed a registry. The repository's
release workflow stages `docs/curves/registry.json`, `covers.json`, and
`cover-links.yaml` beside the executables. Callers may use that exact bundled
registry after a new package is published or supply another explicit path.
Ordinary command and traits inputs are capped at 32 MiB. Registry and cover
graph inputs accepted by the catalog commands are capped at 96 MiB, which is
large enough for the current 34,688,802-byte registry. A larger file or
standard-input stream returns `invalid_input` rather than being partially
parsed.

Command response status and process exit status are distinct and stable:

| JSON `status` | Exit | Meaning |
|---|---:|---|
| `ok` | 0 | Requested bounded operation completed |
| `unsupported` | 2 | Well-formed request is outside the implemented mathematical boundary |
| `invalid_input` | 3 | Malformed JSON, model, certificate, divisor, or operation arguments |
| `error` | 1 | Internal certificate replay or output failure, including a failed stdout write |

Every enveloped response has:

```json
{
  "schema": "hyperelliptic-infrastructure-command/v1",
  "command": "construct | verify | arithmetic | transfer",
  "status": "ok | unsupported | invalid_input | error",
  "result": {}
}
```

The strings separated by `|` above document alternatives; an actual response
contains one string.

## Construct and verify

`construct` accepts a supported elliptic-model JSON shape. It does not look
up a slug or consult a registry. A registry's `model_json` value is one way to
obtain such an object; the surrounding registry row is not accepted. Unknown
model fields are rejected. For example, the model represented by
`icv1-f2m7-t13-616700dd` uses this complete input:

```json
{
  "a": "0x0",
  "b": "0x1",
  "field": "f2m-7-e1a6f45a",
  "form": "y^2+xy=x^3+a*x^2+b",
  "modulus": "0x83",
  "v": "1"
}
```

Run:

```text
./hyperelliptic-cover construct --input f2m7-model.json --output f2m7-cover.json
```

The command constructs the fixed family and immediately replays its geometry
certificate. A verification request contains exactly `model` and
`certificate`. For the same binary fixture, this is a complete request:

```json
{
  "model": {
    "a": "0x0",
    "b": "0x1",
    "field": "f2m-7-e1a6f45a",
    "form": "y^2+xy=x^3+a*x^2+b",
    "modulus": "0x83",
    "v": "1"
  },
  "certificate": {
    "construction": "binary_cubic_pullback_v1",
    "degree": 3,
    "f": ["0x0", "0x1", "0x0", "0x0", "0x0", "0x0", "0x0", "0x1"],
    "genus": 3,
    "h": ["0x0", "0x0", "0x1"],
    "x": ["0x0", "0x0", "0x0", "0x1"],
    "y_0": ["0x1"],
    "y_v": ["0x0", "0x1"]
  }
}
```

```text
./hyperelliptic-cover verify --input f2m7-verify.json --output f2m7-verified.json
```

The supported constructors are deliberately separate:

- odd characteristic greater than three: the fixed quadratic pullback
  `prime_quadratic_pullback_v1`, producing a genus-two monic sextic with two
  rational infinity points; and
- characteristic two: the fixed ordinary binary cubic pullback
  `binary_cubic_pullback_v1`, producing a genus-three odd-degree model with
  one rational infinity point.

For a direct short-Weierstrass model over an explicitly recorded polynomial
basis of `GF(p^2)`, the odd constructor preserves that basis and emits the
same quadratic-pullback family. The exact word-sized quadratic backend then
checks deterministic primality of `p`, irreducibility of the recorded monic
quadratic, and the source equation before enabling balanced arithmetic and
induced maps. Higher extension degrees may still reach verified construction,
but return `unsupported_extension_degree` for those operations. This is an
implementation boundary, not a nonexistence statement.

An unsuccessful bounded construction never proves that no cover exists.
The `construct`, `verify`, and arithmetic `model` paths reject additional
properties even when the required coefficients are otherwise valid.
[pcc:unverified]

## Arithmetic request contract

An arithmetic request is a JSON object with no unknown fields and the
following members:

| Member | Required | Contract |
|---|---|---|
| `schema` | yes | Exact string `hyperelliptic-jacobian-operation/v1` |
| `model` | exactly one curve selector | Exact binary, prime-field, or recorded-basis quadratic-extension elliptic model object accepted by `construct`; a supported odd model reconstructs its split-sextic cover |
| `odd_curve` | exactly one curve selector | Separately typed odd-prime one-infinity or split-sextic hyperelliptic curve object |
| `operation` | yes | `validate`, `identity`, `equal`, `negate`, `add`, or `scalar_multiply` |
| `left` | by operation | Required by `validate`, `equal`, `negate`, `add`, and `scalar_multiply` |
| `right` | by operation | Required by `equal` and `add` |
| `scalar` | by operation | Required by `scalar_multiply`; unsigned decimal or `0x` string |

Operations reject unused operands as well as missing ones: `identity` accepts
none; `validate` and `negate` accept only `left`; `equal` and `add` require
only `left` and `right`; and `scalar_multiply` requires only `left` and
`scalar`.

One-infinity `left` and `right` values are canonical Mumford pairs:

```json
{
  "u": ["coefficient of x^0", "coefficient of x^1"],
  "v": ["coefficient of x^0", "coefficient of x^1"]
}
```

Coefficient arrays are in ascending-power order. The zero polynomial is the
empty array. Coefficients must be canonical field elements; trailing zeroes
are rejected. In particular, binary Mumford `u` and `v` polynomials must not
carry a redundant final zero coefficient. The identity divisor is
`{"u":["0x1"],"v":[]}`.

Split-sextic balanced divisors add the required infinity counter:

```json
{
  "u": ["coefficient of x^0", "coefficient of x^1"],
  "v": ["coefficient of x^0"],
  "n_plus": 0
}
```

The balanced identity is `{"u":["0x1"],"v":[],"n_plus":1}`.
`n_plus` is rejected on binary and odd-prime one-infinity inputs, and is
required on split-sextic inputs. The two representations are not coerced.

Exact-basis quadratic-extension divisors use separate coefficient arrays so
they cannot be mistaken for prime-field coefficients. Each field element is
`[c0,c1]`, meaning `c0+c1*t` in the model's recorded basis:

```json
{
  "u_k2": [["1", "0"]],
  "v_k2": [],
  "n_plus": 1
}
```

The legacy `u` and `v` arrays are empty in a serialized quadratic divisor.
Supplying packed scalar coefficients instead of `u_k2` and `v_k2`, mixing the
two encodings, or using noncanonical basis coordinates is `invalid_input`.

The two curve selectors are intentionally not interchangeable.

### Binary cover arithmetic

For `model`, the tool verifies the elliptic model, reconstructs its fixed
cover, verifies the cover certificate, and then initializes the checked
one-infinity binary Jacobian. This complete request returns the identity on
the F2^7 catalog cover. [pcc:unverified]

```json
{
  "schema": "hyperelliptic-jacobian-operation/v1",
  "model": {
    "a": "0x0",
    "b": "0x1",
    "field": "f2m-7-e1a6f45a",
    "form": "y^2+xy=x^3+a*x^2+b",
    "modulus": "0x83",
    "v": "1"
  },
  "operation": "identity"
}
```

An addition request uses the same `schema` and `model`, plus:

```json
{
  "operation": "add",
  "left": {"u": ["0x1"], "v": []},
  "right": {"u": ["0x1"], "v": []}
}
```

Those members are illustrative fragments to merge into the complete request;
the first binary block is directly runnable JSON.

### Separate odd-prime one-infinity arithmetic

`odd_curve` has exactly these fields:

| Member | Contract |
|---|---|
| `family` | Exact string `odd_prime_one_infinity_v1` |
| `p` | Unsigned odd modulus; values at most 64 bits are checked deterministically, while wider one-infinity inputs retain the library's cached probable-prime screen and therefore carry a primality assumption |
| `genus` | Positive integer |
| `f` | Ascending coefficients of monic squarefree `f`, with exact degree `2g+1` |
| `infinity` | Exact string `one_rational` |

This complete request returns the identity for
`y^2=x^5+x^2+1` over F3:

```json
{
  "schema": "hyperelliptic-jacobian-operation/v1",
  "odd_curve": {
    "family": "odd_prime_one_infinity_v1",
    "p": "3",
    "genus": 2,
    "f": ["0x1", "0x0", "0x1", "0x0", "0x0", "0x1"],
    "infinity": "one_rational"
  },
  "operation": "identity"
}
```

Its complete successful response is:

```json
{
  "schema": "hyperelliptic-infrastructure-command/v1",
  "command": "arithmetic",
  "status": "ok",
  "result": {
    "operation": "identity",
    "context": {
      "family": "odd_prime_one_infinity_v1",
      "field": {
        "characteristic": "3",
        "representation": "prime_residue"
      },
      "curve": {
        "family": "odd_prime_one_infinity_v1",
        "p": "3",
        "genus": 2,
        "f": ["0x1", "0x0", "0x1", "0x0", "0x0", "0x1"],
        "infinity": "one_rational"
      },
      "infinity_configuration": "one_rational_point"
    },
    "result": {
      "divisor": {
        "u": ["0x1"],
        "v": []
      }
    }
  }
}
```

## Prime-field and quadratic-extension split-sextic arithmetic

Passing a supported prime elliptic `model` to `arithmetic` reconstructs and
replays its monic sextic cover, then initializes the distinct balanced
two-infinity backend when the prime is proved by either the complete `u64`
test or the strict Sorenson--Webster `psi_13` bound. It
never applies the odd-degree one-infinity representation to that cover.
[pcc:unverified]

This complete model-derived F5 request returns the balanced identity for
`v^2=u^6+1`, the cover of `y^2=x^3+1` under `(x,y)=(u^2,v)`:

```json
{
  "schema": "hyperelliptic-jacobian-operation/v1",
  "model": {
    "a": "0",
    "b": "1",
    "field": "fp-5",
    "form": "y^2=x^3+a*x+b",
    "p": "5",
    "v": "1"
  },
  "operation": "identity"
}
```

A caller may instead supply the exact split curve through `odd_curve`:

```json
{
  "schema": "hyperelliptic-jacobian-operation/v1",
  "odd_curve": {
    "family": "odd_prime_split_sextic_balanced_v1",
    "p": "5",
    "genus": 2,
    "f": ["1", "0", "0", "0", "0", "0", "1"],
    "infinity": "two_rational"
  },
  "operation": "validate",
  "left": {"u": ["1"], "v": [], "n_plus": 1}
}
```

The canonical triple `(u,v,n_plus)` has `deg(u)<=2` and
`0<=n_plus<=2-deg(u)`. Infinity plus and minus are labelled by
`y/x^3=+1` and `y/x^3=-1`. The implementation checks validity, reduction,
equality, negation, addition, and scalar multiplication. Reference enumeration
is separately capped at `p<=31`; ordinary arithmetic is not an enumeration.

The same operations are available over an exact recorded quadratic basis.
For example, this complete model uses `GF(5)[t]/(t^2+2)` and returns the
balanced identity with `u_k2=[["0x1","0x0"]]`:

```json
{
  "schema": "hyperelliptic-jacobian-operation/v1",
  "model": {
    "v": "1",
    "form": "y^2=x^3+a*x+b",
    "p": "5",
    "k": "2",
    "field": "fpk-5-2-90ac2fda",
    "modulus": ["2", "0"],
    "a": ["0", "0"],
    "b": ["1", "0"]
  },
  "operation": "identity"
}
```

The runtime does not change bases: coefficients, the modulus
`t^2+c1*t+c0`, the cover shift, and all divisor and point coordinates stay in
the recorded ordered basis `(1,t)`.

The same balanced representation now supports the induced maps for a direct
short-Weierstrass prime-field cover and for its checked projective composition
with a Montgomery target model. The checked formulas implement pullback,
arbitrary-class pushforward, the deck action, and both compositions
`pi_* pi^*=[2]` and `pi^* pi_*=1+deck_*`. This map implementation has the same
strict deterministic prime-proof boundary as balanced arithmetic: the
complete `u64` witness set, plus the first sixteen prime bases through 53
under the exclusive Sorenson--Webster bound
`3317044064679887385961981`. A Montgomery request inside that boundary parses
points only in the original Montgomery coordinates and conjugates both maps
through the checked degree-one isomorphism. The prime-field Edwards path uses
its separate branch-complete projective adapter; neither normalized adapter
supplies missing field or subgroup-order evidence. Extension fields remain
unsupported for balanced arithmetic and induced maps except for direct
short-Weierstrass targets over an admitted exact recorded quadratic basis. No
quadratic-extension Montgomery or Edwards adapter is claimed, and higher
extension degrees remain structured unsupported.
[pcc:unverified]

The production-independent split-sextic oracle now has a second exact wrapper
for the composed Montgomery path. Over `F_7` it fixes original Montgomery
parameters `A=3`, `B=2`, cover shift `c=1`, the short model
`y^2=x^3+3x+1`, and source
`v^2=u^6+3u^4+6u^2+5`. It independently obtains `N1=14`, `N2=58`,
`#Jac(C)(F_7)=120`, and `#E(F_7)=12`, then checks all 14,400 source sums,
1,728,000 associativity triples, every pullback and pushforward, and both
composition identities before comparing with production. The exhaustive
support inventory contains 2,608 principal zero divisors, 21 classes with
irreducible-quadratic support, 12 repeated-support classes, 1,989
shared-support pairs, and 1,989 conjugate-support pairs. This is evidence for
one tiny-field fixture only. It does not promote any of the seven live
proof-gated Montgomery bindings or establish family-wide or catalog-wide
coverage, a subgroup result, a solver, scaling, or computational advantage.
[pcc:unverified]

An admitted exact-basis `GF(p^2)` model reaches checked balanced arithmetic
and the degree-two maps. A quadratic model whose characteristic or modulus
does not fit the word-sized exact backend returns a structured field-backend
status, and degree greater than two returns `unsupported_extension_degree`.
All-passing prime moduli outside the strict proof bound return structured
`unsupported_without_primality_certificate`; a Miller--Rabin witness remains
an unconditional composite result at any size. A supplied nonprime, nonsquarefree, nonmonic,
wrong-degree, or malformed balanced input is `invalid_input`, not an
unsupported existence claim. A failed odd-map request is never a
nonexistence result.

### Prime validation and diagnostic bounds

`SplitHyperellipticCurveP` accepts only deterministically proved odd primes:
the complete word-sized test or strong Miller--Rabin to the first sixteen
prime bases below the strict `psi_13` bound. Its response serializes the
method, configured bases, and exclusive bound. The separate one-infinity
`HyperellipticCurveP` still retains its pre-existing cached probable-prime
screen for wider inputs, so callers must not cite that path as a primality
proof. The optional quadratic-extension point-counting reference backend
has the narrower `p <= 4096` boundary, matching the bounded quadratic point
counter: `Fp2Ctx` rechecks that `p` is an odd prime, constructs and validates
a canonical nonzero quadratic nonresidue, and every element operation
canonicalizes both coordinates before use. Forged public element fields
therefore cannot bypass reduction. [pcc:unverified]

The exhaustive point counters are diagnostics, not general large-field
algorithms:

- linear `F_p` enumeration requires `p <= 1,000,000`; and
- quadratic `F_{p^2}` enumeration and `Fp2Ctx` require `p <= 4096`.

Requests outside a checked bound return a structured error where the API is
fallible; convenience wrappers may panic and are not public-input entry
points. These counting bounds do not restrict ordinary exact-basis quadratic
Jacobian arithmetic within its word-sized field-validation contract.

## Transfer boundary and evidence records

The structured `transfer` command supports the checked binary degree-three
family and the degree-two family over direct prime fields or admitted exact
quadratic bases. Every request has exact schema
`hyperelliptic-transfer-operation/v1`, an exact elliptic `model`, one
operation, and only that operation's operands:

| Operation | Required operands | Binary cubic | Prime-field quadratic | Exact-basis `GF(p^2)` quadratic |
|---|---|---|---|---|
| `pushforward` | `divisor` | Elliptic image of any valid reduced one-infinity class | Elliptic image of any canonical balanced class | Same, using `u_k2`/`v_k2` |
| `pushforward_certificate` | `divisor` | Closed-point components, reconstructed support, and component-sum checks | Same checked image as `pushforward`, with the symmetric base-field method identified | Checked exact-basis symmetric norm result |
| `image_endomorphism_certificate` | `divisor` | Checked image endomorphism and kernel relation fields | Unsupported binary-only certificate shape | Unsupported binary-only certificate shape |
| `torsion_projector_certificate` | `divisor`, declared `order` | Conditional projector; exactness of `order` is not checked | Unsupported binary-only certificate shape | Unsupported binary-only certificate shape |
| `deck_transform` | `divisor` | Unsupported odd-only operation | Checked `(u,v)->(-u,v)` action, including the infinity-branch swap | Same in the recorded basis |
| `pullback` | target `point` | Pullback of a rational elliptic point class | Balanced pullback of a rational elliptic point class | Same from `affine_k2` or infinity |
| `pull_push_composition_certificate` | target `point` | Typed `phi_* phi^*=[3]` witness | Typed `pi_* pi^*=[2]` witness | Same identity in `GF(p^2)` |
| `push_pull_composition_certificate` | `divisor` | Unsupported odd-only operation | Typed `pi^* pi_*=1+deck_*` witness | Same identity in `GF(p^2)` |
| `pullback_closed_point_certificate` | target `point` | Fiber and closed-point component witness | Unsupported binary-only certificate shape | Unsupported binary-only certificate shape |
| `generated_subgroup_certificate` | target `point`, declared `order` | Named-generator annihilation, pullback, norm, degree-three composition, and recovery checks | Named-generator annihilation, pullback, degree-two composition, and recovery checks | Same checks; exactness of the supplied annihilator is not inferred |
| `subgroup_status` | declared `order` | Conditional degree-three coprimality/kernel status | Conditional degree-two coprimality/kernel status | Conditional degree-two coprimality/kernel status |

Unknown fields, missing operands, and irrelevant operands are rejected. Target
points use `{"kind":"infinity"}` or canonical affine coordinates. Binary
coordinates are hexadecimal polynomial-basis bitsets; prime coordinates may
be decimal or `0x` strings. Quadratic target points use
`{"kind":"affine_k2","x":[c0,c1],"y":[c0,c1]}` with canonical recorded-basis
coordinates. Binary divisors use canonical one-infinity `(u,v)` pairs and
must not include `n_plus`. Direct prime-cover divisors use canonical balanced
`(u,v,n_plus)` triples; quadratic divisors use the distinct
`(u_k2,v_k2,n_plus)` wire form.

This complete non-F8 F2^7 request checks the ramified infinity composition:

```json
{
  "schema": "hyperelliptic-transfer-operation/v1",
  "model": {
    "a": "0x0",
    "b": "0x1",
    "field": "f2m-7-e1a6f45a",
    "form": "y^2+xy=x^3+a*x^2+b",
    "modulus": "0x83",
    "v": "1"
  },
  "operation": "pull_push_composition_certificate",
  "point": {"kind": "infinity"}
}
```

The successful response binds the exact target model, reconstructed cover
certificate, field degree, source genus, map degree, and formula
`(x,y)=(u^3,u*v+d)`. The composition result contains both the formal
pushforward and `[3]` input and requires `identity_holds=true`.

For a direct odd-prime model, the command reconstructs and rechecks
`v^2=F(u^2+c)` and the map `(x,y)=(u^2+c,v)` before evaluating a balanced
class. This complete request checks the target-side composition over F5:

```json
{
  "schema": "hyperelliptic-transfer-operation/v1",
  "model": {
    "v": "1",
    "form": "y^2=x^3+a*x+b",
    "p": "5",
    "field": "fp-5",
    "a": "0",
    "b": "1"
  },
  "operation": "pull_push_composition_certificate",
  "point": {"kind": "affine", "x": "0", "y": "1"}
}
```

The result explicitly compares the pushforward with `[2]` of the input. The
source-side composition takes a balanced `divisor` and compares the pullback
of its image with the input plus its deck transform. An extension model is
accepted for transfer only when it is a direct short-Weierstrass model over a
deterministically checked, word-sized, irreducible recorded quadratic basis.
The implementation then provides canonical balanced reduction, equality,
negation, addition, scalar multiplication, arbitrary-class pushforward,
pullback, deck action, and both compositions without changing that basis.
Other extension shapes return a structured `unsupported` response after
geometry construction; support is never inferred from construction alone.

The independent quadratic oracle fixes two tiny exact-basis controls. Over
`GF(25)=GF(5)[t]/(t^2+2)` it enumerates 441 Jacobian classes and compares all
194,481 production additions. Over
`GF(49)=GF(7)[t]/(t^2+t+3)` it enumerates 1,443 classes, checks every class,
map, certificate, and a deterministic `1,443 x 96` addition slice by default;
the 2,082,249-pair production comparison is an explicitly ignored focused
release test. The oracle derives a separate two-elliptic-quotient label law,
exercises shared and repeated support plus infinity/deck cases, and includes
off-curve and malformed-divisor mutations. These two fixtures do not establish
family-wide correctness, large-field scaling, or a computational advantage.
[pcc:unverified]

The Montgomery-to-short projective isomorphism is a checked typed module with
exhaustive adapter tests over `p=5,7,11`, including infinity and an independent
group law. It is now composed end to end with the quadratic-cover transfer
API. A complete `p=7` fixture checks all 12 target points and all 72 balanced
classes, both compositions, and pullback/pushforward additivity. All six live
Montgomery normalizations have moduli outside the accepted deterministic
prime-proof range, so no normalized live row is promoted. Edwards
normalization has its own projective transfer adapter, but rows without the
accepted field and order evidence are not promoted by adapter availability.

`pushforward_arbitrary_jacobian_class` handles every valid reduced class of
support degree at most three on the supplied checked binary model. It factors
the support, evaluates each closed point in its residue field, and takes the
Frobenius-orbit norm. Malformed, foreign, or noncanonical divisors fail closed.
The exact polynomial-basis F8 fixture `a=1`, `b=3`, `d=7` remains an exhaustive
control with 486 reduced classes and 236,196 ordered additivity pairs; it is no
longer the implementation's field/model boundary.

That F8 control is a norm-mechanics test, not an injective full-group ECDLP
transfer: its target has order 6, the six norm fibers each have size 81, and
the map degree 3 is not coprime to 6. The generic degree-coprime subgroup
argument therefore does not resolve its full target-group kernel.

The fixed fixture's Jacobian cardinality has a separate machine-readable
[order certificate](fixed-f8-genus3-order-certificate.json). Its
[implementation-separated native replay](../../src/bin/ecdlp_audit/fixed_f8_order.rs)
exhaustively counts `6`, `104`, and `558` points over `GF(8)`, `GF(8^2)`, and
`GF(8^3)`, reconstructs the genus-three zeta numerator
`1-3T+24T^2-48T^3+192T^4-192T^5+512T^6`, and verifies
`#Jac(H)(GF(8))=P(1)=486`. [pcc:unverified]

```sh
cargo run --locked --bin ecdlp-audit -- verify-fixed-f8-order \
  --input docs/curves/fixed-f8-genus3-order-certificate.json --repo-root .
cargo test --locked --bin ecdlp-audit fixed_f8_order
```

That replay is a separate Rust module which does not import the production
binary-curve, Mumford, Jacobian, or transfer arithmetic. It
certifies the order through a separate implementation only; it does not
certify the group structure, reduced-divisor enumeration, `A/B` presentation,
arithmetic law, norm map, homomorphism, pull-push composition, or subgroup
preservation. The adjacent 12-test suite includes the checked-in positive
replay plus fail-closed mutations of claims, equations, counts, encodings,
keys, and the certificate UID.

The generic `subgroup_status` classifier remains conditional on an exact
subgroup order and reports `exact_order_verified_by_command=false`. The more
specific `generated_subgroup_certificate` checks a named nonidentity point
`G`, a supplied annihilator `r`, `[r]G=O`, `[r]phi^*(G)=0`, the relevant
pull-push identity, and recovery through the inverse map degree modulo `r`.
When `gcd(r,degree)=1`, those checks prove injectivity on the named cyclic
subgroup `<G>` even if `r` is only an annihilator rather than the exact order.
They do not prove that `r` is prime or exact, do not describe other source
Jacobian components, and do not establish a computational advantage.
[pcc:unverified]

The F2^7 evidence fixture additionally checks in the same native stack that
the named generator is nonidentity and is killed by the prime 29, and
therefore has exact order 29 before applying the degree-inverse argument. This
is not an independent source-order implementation. A separate fixed-GF(8)
oracle, frozen at producer commit
`e0ae0fe5d09c0492a8b50600e88d0b9da68afef1`, constructs all 486 reduced
source classes
from 233 graph places and 33,856 retained principal divisors without importing
the production source law. It checks all 57,513,726
principal-relation lookups, 114,791,256 associativity triples, 236,196 ordered
pushforward-additivity pairs, every pullback, and both composition identities
before comparing every class operation with production. Exact counters also
pin inert and higher-degree rejections plus repeated, nonsplit, ramified,
shared, and conjugate support. The clean Rust 1.98 replay passed 2/2 and binds
the raw output and whole-Cargo-invocation resource receipt, including its
wrapper-level peak RSS, in the companion draft assessment. This supports the
source law and maps for this one fixed fixture; it has no signed PCC standing
and retains packaged replay, complete hardware/isolation, mutation-control,
named-subgroup, independent-review, and catalog-wide obligations.
The dated 2026-11-18 report is preserved; its
[additive status note](../../research/curve_transfer_infrastructure_20261118/ERRATA-2026-11-19.md)
records this later fixture result without rewriting the earlier evidence.

A separate exact `F_2` control uses
`E: y^2+xy=x^3+1`, `H: v^2+u^2v=u^7+u`, and
`phi(u,v)=(u^3,uv+1)`. It constructs the 20 source classes from principal
divisors without production Jacobian addition, checks all 400 ordered sums,
all 8,000 associativity triples, independently implemented pullback and
pushforward, and both composition identities, and only then compares with
production. This remains independent source-law evidence for a second tiny
general-path fixture; it is not the basis for the 486-class result and does not
establish a catalog-wide oracle.

The conforming machine-readable envelope is
[`../../research/hyperelliptic_cover_infrastructure_20261006/evidence.json`](../../research/hyperelliptic_cover_infrastructure_20261006/evidence.json).
Its F2^7 record binds all of the following:

- ICV1 `icv1-f2m7-t13-616700dd` and EC1
  `EC1N7Ce0hb6d297a2ca08`;
- the exact source `H`, `Jac(H)`, curve morphism, field identity, and bounded
  induced-map domains;
- the supported degree-three composition and exact order-29 subgroup check;
- content hashes and local test receipts; and
- a structured refutation of arbitrary-class pushforward support.

That last item describes the immutable October 6 snapshot, not current binary
support. The dated crosswalk is the generated v2
[`cover-transfer-assessments.json`](cover-transfer-assessments.json), with
structural contract
[`cover-transfer-assessment.schema.json`](cover-transfer-assessment.schema.json)
and a dated
[transfer report](../../research/cover_transfer_assessment_20261013/README.md).
It classifies the exact catalog at commit
`728304718cb0ab6df70da620a908a5f76f175293`: 15,791 maps, 15,789 distinct
cover models, and 979 exact EC1 bindings. Its map profiles contain 165 binary
cubic covers, 14,272 direct prime-field quadratic covers, 30
normalized-target prime-field covers, and 1,324 odd-characteristic extension
covers. Its subgroup profiles contain 142 binary and 837 odd-characteristic
representations. “Assessed” means that every declared claim in that frozen
cohort has an explicit status; it does not mean that every capability is
supported or that later rows inherit a result.

The frozen 2026-11-18 graph had 22,417 maps and 22,415 distinct covers:
174 binary, 20,808 direct prime-field, 30 normalized-target prime-field, and
1,405 odd-extension maps. It links 1,090 EC1 representations: 150 binary, 909
direct prime, 22 normalized prime, and 9 odd extension. Every live
`subgroup_transport` field remains `not_tested` with null evidence. Geometry
coverage and identity linkage do not promote a transfer or subgroup claim.
At that historical snapshot, the separate `transfer-catalog-export` command
replayed the 174 binary maps and their named EC1 generators into a hash-bound
corpus; it did not rewrite those graph fields. The current 178-map successor
inventory and its replay pins are recorded below.

The current exact extension partition is 73 recorded-basis quadratic maps and
1,351 higher-extension maps. The quadratic runtime admits all 73 constructors
in their catalog bases. Of the 27 named extension bindings, 11 are quadratic
and reach the checked generator, composition, coprimality, and recovery path;
the remaining 16 have degree greater than two and stay structured
unsupported. This partition is coverage accounting, not a claim that every
quadratic subgroup has a useful transfer or that a higher-degree transfer does
not exist. [pcc:unverified]

Current binary source has checked one-infinity arithmetic and arbitrary-class
degree-at-most-three transfer. The bounded direct odd-prime backend supplies
balanced arithmetic and the induced degree-two maps for checked split sextics.
Its deterministic proof boundary covers 32,033 live direct-prime maps and 838
named-subgroup records, including the two 73-bit rows at
`p=5902977611310272157103`. Another 278 direct maps and 237 direct named
bindings remain proof-gated, and one direct binding has an invalid target
generator. The 30 normalized maps and their 22 bindings do not receive
direct-backend support because their accepted primality evidence is absent.
The separate exact-basis quadratic backend covers the 73 maps and 11 named
bindings above; the 16 named higher-extension bindings remain unsupported.
The successor odd-corpus partition therefore retains 259 proof-gated bindings,
16 higher-extension gaps, and one invalid target generator. The
seven Montgomery bindings have a composed backend but remain in the proof-gap
bucket because their fields or declared orders lack accepted certificates;
they are not live-supported. The widened live catalog support is therefore
bounded by the recorded fields and models above, not a general extension-field
claim. Numeric exact-order evidence remains a separate per-record field.
The supplied traits file is recorded as advisory provenance and cannot
promote that field. The exporter records non-`unknown` evidence only from its
bounded deterministic small-prime check; the named-subgroup certificate
itself never promotes an annihilator into an exact order. Earlier standalone
evidence includes the order-29 overlay and the
implementation-separated cardinality-486 certificate for the separate fixed
F8 source fixture. The latter is not an EC1 subgroup-order certificate. All
computational-advantage and end-to-end solver costs for both the 15,791-row
historical assessment and the current source-bound inventory remain unknown.
The historical cryptanalysis implementation/custody head
`69b803d2a31f39737674e2a33da623197a304157` mirrors the exact/adapted
12-record source closure through crypto producer
`5c6e43a6f0cffe0afc4c962ff54056716cf6437e`; it does not yet mirror current
binary producer `5829623030e4b1a71b870b4cff25f99e846e2a37` or current odd producer
`13a26504db9a45f1e8763ceddbdbd619d70e0d01`.
The direct and composed transfer
modules are byte-exact; the prime module omits only the unmirrored
operation-pricing module, and the integration test changes only the crate path.
Local implementation validation passed the composed integration target 3 of
3, the focused normalized module 6 of 6, the existing model-adapter regression
3 of 3, the parity verifier 8 of 8, all 12 live parity records, targeted Rust
1.98 `rustfmt`, JSON parsing, exact/adapted comparisons, and
`git diff --check`.

The exact-head custody set has a 27,552-byte workflow at SHA-256
`084795e244e5854fbc18c0a8023c8ef548a6687d968644e096fb8e4e848a809e`,
the unchanged 7,803-byte G3 driver at
`7ac0e9892f1e08c399ab5431716cd13628c2f74f8330db41ea1766ecb5618d9a`,
the 29,406-byte G3 verifier at
`e21b1b79e46717965772e16d854165ae07a50d5e992f35d006918fe386fe064c`,
the 4,489-byte G3 transition at
`2e121138eec70ab8dfca51cc811351a9d987a223d20afc2ab369df91e0c574b0`,
and the 6,307-byte FP transition at
`d8bfa5aff2bf039878bec961b90482deadd0e74fc4745ba0f4b3d5398ed8dd7a`.
The frozen FP and G3 predecessor evidence and the G3 arithmetic replay body
were not rewritten.

Manual exact-head run `44570090434` passed all seven jobs. G3 reached the
arithmetic/proof stage: producer and consumer tests passed; Lean `Descent`
(12 theorems), `ModelTransport` (2), and `CanonicalNorm` (13) passed with zero
trusted declarations; and the final receipt records
`predecessor437+successor431plus6/allinputguards`. G3 job `135722448213`
uploaded artifact `14553252727`, 68,150 bytes, at SHA-256
`8baf6047ef49bb8ab130a46cd512fe42d2af8cae91b81bdb2cfc8e1a3cf8f4ce`.
The docs-only successor head
`0507db1f155ff5e41ebbab1cd0190f4d97a5da71` does not change this
implementation/custody identity. The generated corpus and independent `F_2`
source-law oracle remain crypto-owned and were not copied into cryptanalysis.
The fixed 486-class `GF(8)` independent source-law gate passes locally and has
a read-only mathematical review; required review, signed standing, an
exact-current-head independently downloaded package replay, and catalog-wide
independent divisor-map replay remain open. This receipt is not a Jacobian
index-calculus solver or evidence of a speedup. The assessment does not change
the geometry semantics or browser status fields in `covers.json` and
`cover-links.yaml`.
[pcc:unverified]

Regenerate and check the assessment deterministically with:

```text
node scripts/build_cover_transfer_assessments.mjs --write
node scripts/build_cover_transfer_assessments.mjs --check
python -m jsonschema -i docs/curves/cover-transfer-assessments.json \
  docs/curves/cover-transfer-assessment.schema.json
node research/cover_transfer_assessment_20261013/verify_assessment.mjs
```

The verifier replays membership partitions, claim/evidence bindings, source
pins, and all 15,791 frozen cover formulas. The accompanying Lean package
formalizes
only the conditional group-theoretic injectivity step under an already-proved
push-pull identity, exact finite subgroup cardinality, and coprimality. It does
not construct the maps or certify catalog subgroup orders. A full Jacobian
index-calculus solver remains a separate deliverable. [pcc:unverified]

The historical envelope records the prime F827 cover as an explicit
construction while marking use of one-infinity arithmetic on its even sextic
as `refuted`. That record predates the balanced backend and must not be
silently rewritten. The original PR #1383 artifact contains 115 rows (28
prime and 87 binary); the later audit-baseline catalog contains 121. These
populations must not be conflated.

## Bounded transfer sweeper

`curve-transfer-sweep` is a separate standalone binary for deterministic,
finite candidate inventories:

```text
./curve-transfer-sweep capabilities --output CAPABILITIES.json
./curve-transfer-sweep sweep \
  --request REQUEST.json --registry docs/curves/registry.json \
  --output SWEEP.json
./curve-transfer-sweep verify \
  --input SWEEP.json --registry docs/curves/registry.json \
  --output REPLAY.json
```

It resolves an exact EC1 alias, ICV1 identity/slug, or model. Request v1
retains its original `binary_cubic_pullback_v1` and
`prime_quadratic_pullback_v1` providers. Additive request v2 also admits
`prime_rational_quadratic_pullback_genus3_v1`, with an inclusive canonical
prime-field `gamma` interval. Additive request v3 accepts
`evidence.certificate_replay=exact_registry_named_subgroups`. On the direct
short-Weierstrass prime-quadratic route it then requires the exact registry
model, cover, map, EC1 identity, canonical generator, and declared subgroup
order to bind before replay. The shared typed adapter admits only a proved
prime field and a proved exact prime-order named subgroup, constructs the
pullback class, checks pull-push and push-pull on that named witness, verifies
annihilation and inverse-degree recovery, and records ordinary versus ramified
repeated support. Non-prime orders, missing primality evidence, kernel
intersection, identity-join failures, and arithmetic failures remain distinct
structured dispositions. This is same-implementation runtime replay on exact
named inputs, not a family-wide injectivity or independent-oracle result.

Requests declare inclusive finite parameter bounds, maximum attempts, field
bits, genus, and degree. Search spaces larger than the declared attempt budget
fail rather than returning a truncated prefix; `gamma=0` is retained as a
rejected attempt, not silently skipped. Every declared gamma is also counted
and retained when the target family is incompatible, rather than collapsing
the interval to one incompatibility row. The summary still counts distinct
incompatible families: three retained gamma rows for one family report
`incompatible_families=1`.

Each admitted-primality-proof prime-field `prime_quadratic_pullback_v1`
candidate also records the complementary elliptic quotient of the same source;
other prime-field candidates retain a structured unsupported block with null
target and map. Odd extension-field candidates retain a separate structured
`unsupported_non_prime_field_companion_backend` block with their exact declared
basis scope and null target/map, rather than a bare null. This does not create a
second candidate or consume an unreported search attempt. If
`G(T)=g0+g1*T+g2*T^2+T^3` and the retained source is `v^2=G(u^2)`, the added
target and map are exactly

```text
E2: w^2 = z^3 + g1*z^2 + g2*g0*z + g0^2
pi2(u,v) = (g0/u^2, g0*v/u^3).
```

The record checks the shifted coefficients, source identity, companion
discriminant, and cleared-denominator substitution.  It also records the two
source infinities mapping to `(0,+/-g0)` and the geometric fiber over target
infinity above `u=0`. Separability and infinity behavior are explicitly marked
theorem-derived, while same-field definition follows from the exact checked
coefficients; projective behavior is not mislabeled as a sweep runtime replay.
The legacy backend has focused same-implementation coverage of
`P1*N1+P2*N2=[2]` on arbitrary Jacobian classes, but the sweep records that
full-Jacobian identity as not replayed per candidate. For `p<=4096`, the older
`p<2^31` bielliptic backend is invoked only when its
rational-Weierstrass-point conversion is available; E1
and E2 generic-fiber counts are retained separately.  Larger supported fields,
missing rational Weierstrass points, and moduli outside the accepted
deterministic primality-proof range receive distinct non-runtime dispositions.
The result summary counts primary candidates separately from nested companion
maps and retains exact-construction, structured-unsupported, runtime-replayed,
and per-disposition companion counters. Both natural cross composites
`pi2_* pi1^*` and `pi1_* pi2^*` are zero: neither injects a nontrivial subgroup
of the other elliptic factor. The nested target and map are
sweep-internal records, are not promoted to EC1/ICV1/CV1, and establish neither
subgroup preservation, a solver, nor an advantage. [pcc:unverified]

Every output retains exact coefficients, map formulas, field, degree, attempt
dispositions, subgroup obligations, and separate
construction/arithmetic/transfer/solver statuses. The original polynomial-map
families retain their HC1/CV1 identities. The rational genus-three family
emits hash-bound, sweep-internal source/map records; those nested records are
not asserted to validate against an HC1/CV1 or other catalog schema and are
not promoted to the current cover graph. “Exhaustive” means only the declared
finite family and bounds. Zero candidates is not a proof that no cover,
isogeny, correspondence, higher-dimensional representation, or transfer
exists. The sweeper is not an index-calculus solver and does not establish an
advantage.

The `curve-transfer-sweep-capabilities/v1` inventory lists eight repository
shapes and marks the binary-cubic, prime-quadratic, v2 rational
prime-genus-three, and v3 exact direct-prime named-subgroup replays as
integrated request families. The v3 F5 fixture resolves
`EC1P3Cfphe20cb33f3186`, the curve `y^2=x^3+1`, source
`v^2=u^6+1`, map `(u,v)->(u^2,v)`, and the exact order-three generator
`(0,1)`. It checks the ramified repeated-support pullback, pushforward
`[2](0,1)=(0,4)`, inverse `2 mod 3`, and push-pull on the named pullback
witness. This fixture is also within the separately implemented 36-class F25
root/orbit oracle's scope, but the sweep replay itself remains
same-implementation evidence.

For the v2 rational genus-three family, the typed constructor checks
smoothness, genus, and the
cleared-denominator identity. Degree, separability, and infinity behavior are
theorem-derived from the checked family witnesses/local valuations, not
independently runtime-verified. The candidate statuses say
`map_degree=theorem_derived_degree_2_from_checked_family_witness`,
`map_separability=theorem_derived_separable_in_admitted_odd_characteristic`,
and `infinity_behavior=theorem_derived_from_checked_family_witness`. The
checked one-infinity Jacobian backend is recorded as available but not
replayed for the v2 rational candidate, and no typed pullback is bound to it
(`point_class_pullback=legacy_bounded_backend_not_bound_to_this_typed_candidate`).
The bounded u64 toy pullback belongs only to the legacy selected-instance
`nist_genus3_hyperelliptic_cover_v1` capability. Arbitrary-class pushforward,
compositions, and subgroup transfer remain unsupported or unverified for that
v2 family; v3 changes only the exact named direct-prime witness described
above. Solver evidence and advantage remain unverified everywhere. The
bielliptic atlas and legacy constructor remain separate bounded tools. The
plane-quartic row is an elliptic norm projection without a full quartic
Jacobian group, and the small-`F_2` factor search constructs no transfer map.
See
[`CURVE_TRANSFER_SWEEP.md`](CURVE_TRANSFER_SWEEP.md) for the exact routing and
claim boundaries.
[pcc:unverified]

The v2 gamma interval uses inclusive `u32` bounds. Its total attempt box must
fit `max_attempts`, with a hard ceiling of 100,000. The integrated rational
genus-three provider accepts direct short-Weierstrass targets in
characteristic `p>3` only when the modulus has the deterministic `u64` or
`psi13` primality-proof status; other characteristics, proof statuses, and
normalized target models remain structured unsupported. The same limits are
machine-readable in its capability row's `parameter_box` and `admission_gate`
objects.
[pcc:unverified]

## Catalog export

Rebuild the existing cover catalog directly from the exact registry:

```text
./hyperelliptic-cover catalog-export \
  --registry docs/curves/registry.json \
  --output covers.json
```

The exporter preserves exact coefficients and curve identifiers. Schema
validation alone is not a mathematical certificate: consumers must also
recompute EC1/ICV1 identities, resolve evidence and implementation references,
replay the cover equations and infinity checks, and enforce each declared
domain boundary.

The exported catalog identifies its wrapper with
`generated_by = "hyperelliptic-cover catalog-export"`. Its
`producer_source_sha256` is SHA-256 of the exact UTF-8 checker source, model
normalization source, and `hyperelliptic-cover` wrapper source concatenated in
that order. At this revision that digest is
`268584944f0b8fdd90c27022d28c015433d31e99c73f12808656853aeb55484e`.
Read the value from the exact export rather than copying a digest from an
earlier revision. Changing any of the three producer inputs changes the
provenance digest, so this literal must change with them. Both
`hyperelliptic-cover catalog-export` and `curve_cover_check` require callers
to supply a registry path; the release archive bundles one, but neither
executable embeds it.

### Binary named-subgroup certificate export

The second exporter replays the exact live binary map rows and every linked
EC1 generator rather than rebuilding geometry alone:

```text
./hyperelliptic-cover transfer-catalog-export \
  --registry docs/curves/registry.json \
  --cover-graph docs/curves/cover-links.yaml \
  --traits docs/curves/traits.json \
  --producer-commit 0123456789abcdef0123456789abcdef01234567 \
  --rustc-version "rustc VERSION" \
  --output binary-transfer-certificates.json
```

Use the actual forty-lowercase-hex revision containing the producer and its
actual compiler version; the placeholders above are only command-shape
examples. The output schema is
[`binary-subgroup-transfer-certificates.schema.json`](binary-subgroup-transfer-certificates.schema.json),
with the claim boundary and semantic replay obligations in
[`BINARY_SUBGROUP_TRANSFER_CERTIFICATES.md`](BINARY_SUBGROUP_TRANSFER_CERTIFICATES.md).
The producer binds the registry, graph, traits input, source digest, exact
ICV1/EC1/HC1/CV1 identities, witnesses, and separate exact-order evidence.
Schema validation does not establish hash preimages, cross-file completeness,
or arithmetic correctness; replay and independent evidence gates remain
required.

Replay a saved corpus with the installed executable and the exact three input
documents:

```text
./hyperelliptic-cover transfer-catalog-verify \
  --input docs/curves/binary-subgroup-transfer-certificates.json \
  --registry docs/curves/registry.json \
  --cover-graph docs/curves/cover-links.yaml \
  --traits docs/curves/traits.json \
  --expected-sha256 CORPUS_SHA256 \
  --expected-bytes CORPUS_BYTES \
  --output binary-transfer-certificates.replay.json
```

The hash and byte arguments are optional as a pair. When present, they are
checked before parsing. The verifier then rebuilds the graph, replays every
map and named generator, regenerates the complete corpus using the saved
caller-supplied producer strings, and requires byte-for-byte equality with
the producer's canonical pretty JSON (including the trailing newline). Exit
status `0` means an exact complete replay, `1` means an exact corpus containing
failed records, and `3` means malformed, noncanonical, stale, foreign, or
semantically different input. `producer.git_commit` and `rustc_version` remain
caller-supplied metadata; a successful same-implementation replay is not an
independent execution attestation or a claim of exact order where the record
still says unknown.

The current producer corpus, with its 2026-12-13 shared-input custody refresh,
is 501,724 bytes with SHA-256
`a52df477ad00f70859012f7e1144850bd34aa6611afaddeda57fd6d11374697c`.
Relative to the preceding `58296230` corpus, exactly the registry and
cover-graph digests change; every map, named record, status, check, producer
field and source-manifest field is unchanged.
It records producer revision
`5829623030e4b1a71b870b4cff25f99e846e2a37` and length-framed producer-source
digest
`a4a171e550b1d8a38e2bf26ae8dcb5cfdb979b9198377bbacde6961f29e34821`.
Its bounded population is 178 binary maps: 146 maps carry 149 named-generator
bindings and 32 have no named subgroup input. All 149 named bindings pass the
recorded transfer obligations and none fail. Generated-subgroup cardinality is
`proved` for 101 records and remains `unknown` for 48; this does not by itself
establish the exact cardinality of a subgroup whose record lacks independent
exact-order evidence. Canonical same-implementation replay is recorded by the
1,681-byte
[`binary-transfer-catalog-canonical-replay-58296230.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-58296230.json)
at SHA-256
`e83849b1a428ef53669e13ce155a048474acecd461df48014376571998804e6c`.
Repository source replay binds 21 files in the 4,959-byte
[`binary-transfer-catalog-source-replay-58296230.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-58296230.json)
at SHA-256
`5a05f1b70241f8d4021c6b9b7eb5f381058b98c89e6c4e0eb3711640fe522884`.
[pcc:unverified]

The immutable immediate source-custody predecessor is producer
`216248adc2f097ec045323a65a0e5afa5157e19b`: its 501,724-byte corpus has
SHA-256
`6b5fa817327b254acd0844672f9c4ee7192669e23ffa6fd5dabcb38a02308de6`
and source digest
`95de16676f9a887f7cb9df3afdb86c335ad11912cf1c40cc113e36275a6deed7`.
Its retained canonical and source receipts are
[`binary-transfer-catalog-canonical-replay-216248ad.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-216248ad.json)
and
[`binary-transfer-catalog-source-replay-216248ad.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-216248ad.json),
at SHA-256
`3c238ee590da3457453ad3a4d5c6a62af0b7d91926e00bfb08c9d49e0ad3a507`
and
`62633fbc9e3ff06fdb044ea283b82595090ae07f718f51f95c71623a40926038`.

The next immutable source-custody predecessor is producer
`7331422505ee752384d5a396d8535425915119e8`: its 501,724-byte corpus has
SHA-256
`86b6b3b3c80f36f0a53eaf533327ac0b013b07850dc880bb24060662f14f439d`
and source digest
`4643f720673a90293fb6877e21d39160431eebde23e0b7169a23876eca7d9743`.
Its retained canonical and source receipts are
[`binary-transfer-catalog-canonical-replay-73314225.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-73314225.json)
and
[`binary-transfer-catalog-source-replay-73314225.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-73314225.json),
at SHA-256
`3790efc742fffc99566854af4b49364d3904cf4724877eee0431f3932751bfca`
and
`56bcab651eda89745f1ae24f8523d22565398cb0898da8a0102089b85959046c`.
Canonical comparison after deleting each top-level `producer` value and each
corpus's `inputs.registry.sha256` and `inputs.cover_graph.sha256` custody
digests verified that the current corpus is identical to `216248ad`. The
retained comparison from `216248ad` to `73314225` needs only the top-level
`producer` deletion and has the same result. Thus
`58296230 -> 216248ad -> 73314225` is a source-custody chain with identical
maps, bindings, witnesses, and dispositions, not an inventory or status
expansion. [pcc:unverified]

The older material-inventory predecessor is producer
`9500a033722e819c27e7fa55541225bb7070feb8`: its 495,590-byte corpus has
SHA-256
`e67070928040d848b503954db224e6a0e708b77ddac6f428c2bdbd9a71e1f3c4`
and source digest
`50892e9496842d9c55e6b86ead4f4779a3bd6735c35376ccc0d93f0002dd0509`.
Its retained canonical and source receipts are
[`binary-transfer-catalog-canonical-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-9500a033.json)
and
[`binary-transfer-catalog-source-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-9500a033.json),
at SHA-256
`cf432476c02a5b75f94231da784db09b3d5f5ebb1ada1f6c7a371d054db3211f`
and
`6d570a637e2c670108d35c910e2a1908f98725ea3405c066bbf6fe6be3d02222`.
Relative to `9500a033`, the current inventory adds two maps and two named
bindings, so it is a semantic successor rather than a producer-metadata-only
refresh.

The older source-custody predecessor from producer
`1f731506ba168593c0d51ec1d42faa51ee836ab7` also remains immutable: its corpus
has SHA-256
`8d8fb1de5ea139ee76fdb95878d4dd2670115508c34611ed8ff3bbfa3b06fcd1`
and source digest
`3d4ee6e7cad7361d674c433da1b2b6c901c770c00d2e85e52e5b7ac111ac708b`;
its canonical and source receipts remain
[`binary-transfer-catalog-canonical-replay-1f731506.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-1f731506.json)
and
[`binary-transfer-catalog-source-replay-1f731506.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-1f731506.json),
at SHA-256
`0f02058124b32cba4d388c265de2c3bef570545575c0861dd7f1d836bc7e3d3e`
and
`34e63daa526c5357d8733e4e475426204cfceede6db2ad953862974432fe9914`.
[pcc:unverified]

The older metadata-only predecessor at package head
`801f034025306ef71ae13cb9356dd8584a1659c7` bound registry
`2e927513f51802827ee918068a71462b86ef07601e8f236b987508b2eb2195f0`
and cover graph
`13273d6361fa6166cef3ef1690639e747e99a65674dba90bbfb4d4672039f348`;
its corpus/canonical/source hashes were respectively
`35b15eac1b4bbd0e74fe4ef013de39565b66de20bd667cf23d4ffc5f31344bfa`,
`b9ae6839a23b94a6ad524bd4b76c46d9e0b76da15eb0f89647bf47c4164130a3`,
and
`44b322e2c93af7fcb32749a448a11d7413d584008e484d338eb292f2c10cd665`.
The current registry/graph hashes are
`4d05f2a381fac7f4e9a79ab2f42257410af0e4c62414498c973f9a381ab5c2f9`
and
`60dd4652a7b280130c820f70468041f148baf94d2d308616efc626d8946fa001`;
these metadata inputs distinguish that package-head predecessor from the
later source-custody successors. [pcc:unverified]
The local corpus-producing `hyperelliptic-cover` executable is 27,498,760 bytes
at
SHA-256
`8b5519a5ec60890c683d5863edcbbb2324992ac8274fba763a98b2a91922b208`.
It was built from exact `58296230` source with Rust 1.98.0 and
`--no-default-features` under the local memory ceiling. These are local
producer and same-implementation replay records; hosted default-feature
replay, an independent arithmetic oracle, the cryptanalysis mirror, and
required review remain open.

The earlier pre-compile-fix binary predecessor remains historical evidence.
Producer `fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb` emitted a 495,590-byte
corpus at SHA-256
`f13ba7aeca4735bc8d9d88ae9adb82e5fc3f2a8bcf353f111892bda0a675992a`
with source digest
`dd095205672b78b21e451a431ebd921870cdc0a0db44cab61e26b190bf30b3e4`.
Its retained canonical receipt
[`binary-transfer-catalog-canonical-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-fcd3eb16.json)
has SHA-256
`66f887352b93c348c06e592e6d4bf49cd28bbdc0ebb7e84236f2b2f6b2caa4f9`,
and its source receipt
[`binary-transfer-catalog-source-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-fcd3eb16.json)
has SHA-256
`2baafb39ede15e37bb2725815841cd7abdf0176cffa75333711d41a1e89189a4`.
At that historical custody layer, the odd corpus received its own `216248ad`
successor; `73314225` was its immediate source-custody predecessor,
`9500a033` was the older material-inventory predecessor, and `fcd3eb16`
remained older historical source-custody evidence. The later `bd05bbb3` and
`0eba829f` predecessor custody layers, the `16fc9335` S56 inventory successor,
the `f9f2d566` test-fixture/source-custody successor, and current `13a26504`
same-inventory custody successor are recorded below.

For the historical 2026-11-19 source-custody package, `CORPUS_SHA256` is
`a55c7f9a0c836614281388f19b3b31fa622eeb1650ddc00c59e4e78562471392`
and `CORPUS_BYTES` is `500924`. It records producer revision
`5c6e43a6f0cffe0afc4c962ff54056716cf6437e` with length-framed producer-source
digest
`e7a12f60c219624b2442bb54a79bb114ad8c89cfd1d33f6f0ca4643af7bae7dd`.
That source frame includes the binary-module re-exports and the deterministic
primality implementation and word-sized helper used by exact-order evidence.
Release run `44605953074`, Rust GNU job `135849755976`, passed 8/8 source
controls, the 21-file source-tree replay, native installed-layout catalog
replays and receipt comparisons at evidence head `3f4706b2…`, then uploaded
artifact `14572815365` (104,468,194 outer ZIP bytes; SHA-256
`5bc9e50d956b80942001107d331e018ee78ea152beadca3e159023f62c5fc290`).
Independent download remains proxy-blocked. The post-run durable job-side
record is
[`standalone-package-run-44605953074.json`](../../research/curve_transfer_infrastructure_20261118/standalone-package-run-44605953074.json),
6,612 bytes with SHA-256
`53495a6193d2e7efc5c61d9644497919309a1dab610987b6909ee62023803d34`.
It was created after the run and was not included in the observed archive;
the archive staged the two prior package-run receipts.
The repository-mode 21-file Git-tree verifier
and receipt additionally reproduce `e7a12f60…` with replacement objects
disabled and logical paths checked against their normalized `include_str!`
targets. Its 8/8 local controls and the exact-head release replay pass. Scoped
successor curve run `44635831391` at exact head `d8df2130…` has green
assessment (`135953993465`), Lean (`135953993801`), and certificate
(`135953993705`) jobs. The certificate job passed the combined cover/Jacobian/
transfer/CLI/source/corpus controls, optimized independent oracles and
odd-transfer controls, native-plan and fixed-F8 replays, Rust standards check,
the 22,417-model registry-only Python join/idempotence check, final curve-cover
check, and sparse-safe browser unit controls. Cover-report artifact
`14584593258` is 10,085,870 outer ZIP bytes with GitHub digest
`8245be500a890b32ffa6818cc65adc3859c6d09dc6f26aa01448c7a4af8bda82`.
The Python gate intentionally uses `--check --registry-only`: it does not
resolve or silently bypass the pre-existing global IC display-input mismatch.
The browser controls do not establish freshness of the unhydrated checked-in
browser data; a fully hydrated browser freshness replay remains open. This
source receipt does not attest the executable build or supply an independent
arithmetic check.
The earlier `67142558…` / `e0ae0fe5…` and `f402ccd4…` / `8c61e842…` corpora
remain historical evidence, not the current same-implementation replay target.
[pcc:unverified]

For the historical 2026-11-18 graph, the expected bounded population is 174
binary map records, 147 maps with 150 named generator bindings, and 27 maps
without a named subgroup input. Of the 150 bindings, 102 have locally proved
exact generated order and 48 deliberately retain unknown exact order; none
failed the recorded transfer obligations. A nonzero process exit accompanies
any retained failed obligation. Successful named-generator records prove only
the scoped injectivity result described above. They are not solver, timing, or
computational-advantage records.
[pcc:unverified]

## Odd-characteristic catalog certificates

`odd-transfer-catalog` is a separate standalone exporter and exact replay
tool. Its command
contract and fail-closed exit semantics are documented in
[`ODD_SUBGROUP_TRANSFER_CERTIFICATES.md`](ODD_SUBGROUP_TRANSFER_CERTIFICATES.md).
The current 2026-12-13 local successor is a 26,139,014-byte canonical corpus
with SHA-256
`585651509164e4204b0558aa221cc6f7139bcece6c5f4d48de4a74eb20c51c08`.
It records producer revision
`13a26504db9a45f1e8763ceddbdbd619d70e0d01` and length-framed producer-source
digest
`6983dd662f6f3ba95bedc72c8b6f82bab14b33935ffb817ff71c282836d5bb9b`.
The 33,767-map population contains 32,313 direct prime-field maps, 30
normalized-target prime-field maps, 73 exact-basis quadratic maps, and 1,351
higher-extension maps. Its 1,126 named bindings partition as 850 supported,
259 proof-gated, 16 structured unsupported for extension degree greater than
two, and one invalid target generator. Eleven supported bindings use the
quadratic backend; the supported direct/extension records contain 692 ordinary
and 158 ramified repeated-support witnesses. A failed or unsupported row is
not a nonexistence result. Canonical same-implementation replay exits `1` for
the deliberately incomplete binding population and is recorded by the
2,644-byte
[`odd-transfer-catalog-canonical-replay-13a26504.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-13a26504.json)
at SHA-256
`87dbce2ec555ee8535a1e9e96462572506440f4c603c46fe2bbba44c9a416a03`.
Repository source replay binds 33 files plus the conditional proof artifact in
the 798-byte
[`odd-transfer-catalog-source-replay-13a26504.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-13a26504.json)
at SHA-256
`1cb3cc4be20fa6079b412a8a7a57c7d442ab6552be34f2cfac31dab0d40dabca`.

The immutable immediate same-inventory source-custody predecessor is producer
`f9f2d5662202b06314294602537b56c0908784f9`, whose corpus/source hashes are
`6ae9423ff92679c450bc4b27784a23934a346b546fe330112c1d612a4c3b9d1f`
and
`60ae505e2da53b6d68301aaf4aa26721b241f8390864a65d200b4d3a8cba64c4`.
Deleting only the top-level `producer` object gives SHA-256
`36f91022007df3f7512203881e1d3009a33fa0ce1e11c9930d706409f760059f`,
and the complete records array gives
`f38509b9d91a74ffe8c1b2bcc8056240043583f193303d5396ba443bd1e9ec25`
for both f9 and current 13a. The curated 33-path receipt is not a full compile
closure: the newly merged 1,091,144-byte resultant module is outside the
curated path set, while the exact executable hash below identifies the built
artifact.

An earlier same-inventory source-custody predecessor is producer
`16fc9335d83af76d0d3611bba772fd4e26f8fc81`, whose 26,139,014-byte corpus
has SHA-256
`912e79c5747acd7534a10c6977d9a2cba56613d0c2416fc3b432cf18aab1ef19`
and source digest
`4093d06303d78dc3395d33d65675a3eb409158cd05e12f8e512e6e17ca6cb756`.
Its focused suite passed 13 of 14 tests; the sole failure was a stale pre-S56
live-partition expectation, not transfer arithmetic. Producer `f9f2d566`
corrects that test fixture and rotates custody while retaining an identical
normalized corpus and records array.

The immutable immediate inventory predecessor is producer
`0eba829f08dc2d1406f92de5e2d88cda33fc69c3`; its 33,766-map,
1,125-named-record corpus has SHA-256
`10d594c6eaa7f04a0657a27464974afd95deb9c92de298415e3e928d0c91219f`.
The current corpus adds exactly the restored S56 direct-prime row and supported
named binding, while every common map record is unchanged. Older
equal-inventory custody layers include `bd05bbb3` and producer
`216248adc2f097ec045323a65a0e5afa5157e19b`, with source digest
`78e5dde7af39d195508a399d032e383df6cfc45b5e5349b29850f460b59dc17a`;
its corpus SHA-256 is
`5f5a0fa59a9d16bb846bba41c81cc0f5a38aa2d6af3162a98944b1b60f8901f6`.
The earlier source-custody predecessor is producer
`7331422505ee752384d5a396d8535425915119e8`, with source digest
`7c101bb25950af7281f4345e5a3f0a8ab5a5e72213dfc1115f475e761096bd87`,
whose 26,134,882-byte corpus has SHA-256
`7c066a807ec0555a96c5fca13bd6d1336bbf08f8d141415dcd55864ea1c44ce1`.
Its retained 2,644-byte canonical and 798-byte source receipts are
[`odd-transfer-catalog-canonical-replay-73314225.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-73314225.json)
and
[`odd-transfer-catalog-source-replay-73314225.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-73314225.json),
at SHA-256
`c0b3be8f7d3fd3d22e721cde347eb20b3bb9b281139412f64202616fe9f3c4f2`
and
`3da1c189fef9a35a6394581e84fd674e79d8172a60179851bed16f6b4d7b9718`.
Canonical comparison after deleting only the top-level `producer` value
verified identical maps, bindings, witnesses, and dispositions among the
`0eba829f`, `bd05bbb3`, `216248ad`, and `73314225` predecessor custody layers.
The current corpus is a one-map, one-supported-binding S56 inventory expansion;
it does not change any common predecessor row. [pcc:unverified]

The older material-inventory predecessor remains immutable. Producer
`9500a033722e819c27e7fa55541225bb7070feb8`, with source digest
`e413040eee307d08744fbefb3ef7a705a12899aa59943abcbafb07bfddd7f4cc`,
emitted the 25,956,782-byte corpus at SHA-256
`5c03df41947a114a93ac5a1ca9b90dd3a2220d5861e3ad4c490885509d333254`.
Its retained 2,641-byte canonical and 798-byte source receipts are
[`odd-transfer-catalog-canonical-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-9500a033.json)
and
[`odd-transfer-catalog-source-replay-9500a033.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-9500a033.json),
at SHA-256
`eb860cf6debd0e21e3d367f86ed7981bc2f3bc8df5b9613d8d9da19244e1f98e`
and
`e284830018bcd8b08fa7517c7426b93866db4b61eef70efa504f7702f0fda782`.
Relative to `9500a033`, the current inventory changes maps, bindings, supported
witnesses, and structured dispositions, so it is not metadata-only and is not
semantically equal after deleting `producer`.

The older source-custody predecessor remains historical. Producer
`fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb`, with source digest
`427d025fa7767d41ea2869874cdb5c28288a868c2df9145002625fc17e866a78`,
emitted the 25,956,782-byte corpus at SHA-256
`90817ceffb24c9ab1e55f2529196d6864e01c1cf2d468e5c47ad860572d54b2b`.
Its retained 2,641-byte canonical and 798-byte source receipts are
[`odd-transfer-catalog-canonical-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-fcd3eb16.json)
and
[`odd-transfer-catalog-source-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-fcd3eb16.json),
at SHA-256
`1aee743a25725b0374909346c2c6246910e15e076dcb4f09248355db969772f9`
and
`5889d3a64c7154f2ce0ef6dd6dec0f01ba2cb486b486fcaa7734bc47dcde0607`.
[pcc:unverified]

The older package-head `801f034025306ef71ae13cb9356dd8584a1659c7`
metadata-only predecessor used registry
`2e927513f51802827ee918068a71462b86ef07601e8f236b987508b2eb2195f0`
and cover graph
`13273d6361fa6166cef3ef1690639e747e99a65674dba90bbfb4d4672039f348`;
its corpus/canonical hashes were
`3bbf098df06ab8dc9d3604dbce0e1d629a47cb9b7a97889d92bb47df80ee7485`
and
`0979d85a5be31a62bcbe7d5178dace2b7d0537895f3eeff3bcc28b95a29f3076`,
while the source receipt was byte-identical to the immediate predecessor.
That historical successor changed only the registry and cover-graph input
digests. [pcc:unverified]
The exact clean Rust 1.98.0 `--no-default-features` current-producer
`odd-transfer-catalog` executable is 10,391,664 bytes at SHA-256
`0a20dd56c95c267553a7cba404cbcefd3c45e8e9a3b6d7e148be9dd7595162dd`.
It was compiled under the local memory ceiling. Packaging, hosted
default-feature replay, an independent divisor-map oracle over this full
population, cryptanalysis mirroring, and required review remain open. No row
supplies relation collection, target decomposition, a solver, scaling support,
or computational-advantage evidence.

The historical 2026-11-19 tracked 17,879,292-byte canonical corpus has SHA-256
`1ecfabcdaecc3e00d78ab2ce7eebeb94607e1c2c224f261fb5718a4f53b65268`.
It was generated from clean producer commit
`8c94831426fa35040fa7b38b1379299bf6e6d957` with framed source digest
`a5412b92e5e027b281d79c541cc34df130e16d9c71a7034f2065c6e181d8b3ef`
over 29 source files. Its binding partition is 675 supported direct, 240
proof-range unsupported, 0 kernel-intersection unsupported, 15 Edwards
normalized-backend unsupported, 9
extension-backend unsupported, 1 failed invalid generator, 0 other invalid,
and 0 transfer-arithmetic failures. Canonical same-implementation replay exits
`1` with `verified_named_subgroup_incomplete`; repository source replay exits
`0` after binding all 29 source files and the Lean artifact to the producer
commit. Malformed or stale input exits `3`.

That historical corpus is additional evidence, not a rewrite of the generated
graph.
At that historical producer revision, the seven Montgomery bindings used the
composed backend but remained proof-gated because accepted field/order evidence
was absent; all fifteen Edwards rows and the extension rows still needed their
typed backends. The one invalid generator
is not relabelled as a missing proof. The recorded Rust compiler label is
caller-supplied and unverified, and the local unsigned Lean theorem proves only
the conditional structural implication under supplied hypotheses.
Independent downloaded-package replay, exact-current-head stable publication,
and the remaining source-order certificates are separate release gates.
Trusted artifact migration selected that exact 17,879,292-byte corpus but
stopped on an ambiguous S3 HTTP 403 before any upload, manifest staging, or
remote-byte replay. Repository documentation records the configured write-once
store as externally disabled. Store restoration and exact full-byte replay are
therefore a custody/shipping blocker, not an arithmetic failure. The corpus
supplies no relation solver, key recovery, scaling result, or
computational-advantage evidence.
[pcc:unverified]

The earlier 17,879,352-byte `7c60fc…` pre-composition corpus from producer
`e0ae0fe5…`, with partition 675/233/22/9/1, remains immutable historical
evidence.
