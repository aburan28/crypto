# Automatic hyperelliptic cover checks

`curve_cover_check` constructs and replays explicit covers **H -> E** for
the supported elliptic model forms in the ICV1 catalog: short Weierstrass
models over `GF(p)` and over extensions `GF(p^k)` with `p > 3`, and ordinary
binary models. Findings are in
[`covers.json`](covers.json), joined to [`registry.json`](registry.json)
by slug **and the full SHA-256 of the exact model JSON**. The registry's
model and EC1 identities stay unchanged. The lab browser shows the finding
and certificate on each curve page.

```sh
cargo test --bin curve_cover_check
cargo run --bin curve_cover_check --
cargo run --bin curve_cover_check -- --check
python3 scripts/build_lab_browser.py
```

`--registry PATH --output PATH` accepts another ICV1 registry. `--check`
recomputes the report, including all equations and checks, and requires
byte-identical saved output. It rejects stale registry/source digests and
altered certificates. No network or external algebra service is used.

## What a finding means

| Status | Meaning |
| --- | --- |
| `verified_over_declared_field` | Explicit polynomial map, nonsingularity conditions, genus and degree checks pass over the specified field. |
| `unsupported` | These constructors do not handle the model or characteristic. Existence stays null. |
| `invalid_input` | Field, coefficient or elliptic nonsingularity checks failed. Existence stays null; the batch retains the row and exits unsuccessfully. |

An identity mismatch, duplicate slug or malformed registry aborts the batch.
A failed candidate never becomes a claim that *no* cover exists. These
constructors are complete for the stated supported model families; they
are not an exhaustive search over every genus, degree or correspondence.
Minimum genus and minimum degree remain null.

Prime moduli pass a fixed 20-base Miller-Rabin screen. This is **not a
primality proof**: that field's primality remains an explicit registry input
assumption, including when a row says `verified_over_declared_field`.
Binary defining polynomials pass the exact Rabin irreducibility criterion,
and so does an extension's modulus `t^k + c_{k-1}t^(k-1) + ... + c_0`, over
`GF(p)`: `t^(p^k) = t`, and `gcd(t^(p^(k/l)) - t, f) = 1` for every prime
`l | k`. An extension's field label must be the one ICV1 derives from `p`,
`k` and the modulus, and its prime `p` passes the same screen as a prime
field's.
Canonical coefficients, field-label consistency and the elliptic
discriminant condition are checked. Field sizes above 4096 bits are rejected.
The checker certifies model geometry, not the catalog's group order,
generator or EC1 subgroup parameters.

The certificate stores ascending-power coefficient arrays for

`H: v^2 + h(u)*v = f(u)` and `x = x(u), y = y_v(u)*v + y_0(u)`.

A field element is one `0x` integer: a prime-field element itself, a binary
element its polynomial-basis bits, and an element
`e_0 + e_1*t + ... + e_{k-1}*t^(k-1)` of `GF(p^k)` the integer
`e_0 + e_1*p + ... + e_{k-1}*p^(k-1)`.

The curves mean their smooth projective models. The verifier substitutes
the supplied map into the target equation, reduces using H's equation,
and checks both the constant and v coefficients. It separately checks
the construction's genus and degree hypotheses; an equation identity
alone would not certify them.

## Prime characteristic greater than 3

For `E: y^2 = F(x) = x^3 + a*x + b`, choose the first
`c in {0,1,2,3}` with `F(c) != 0`. Such a c exists: a cubic has at most
three roots and these four elements are distinct. Construct

`H: v^2 = F(u^2+c)`, with `(x,y)=(u^2+c,v)`.

The verifier checks that the resulting sextic is squarefree, using
polynomial gcd with its derivative. This also follows from E being
nonsingular and `F(c) != 0`: a repeated root would force either `u=0`
or a repeated root of F. Thus H is a geometrically integral hyperelliptic
curve of genus 2. Both H and E are quadratic over their coordinate lines;
the line map has degree 2, so the function-field tower gives
`[K(H):K(E)]=2`. The map is separable and defined over the **same** field.

**Over an extension `GF(p^k)`** the construction is the same, under the
same name (`prime_quadratic_pullback_v1`): nothing in it uses that the field
is prime. The constants `0, 1, 2, 3` are distinct in characteristic
`p > 3`, the cubic still has at most three roots, and squarefreeness is the
same gcd, taken over `GF(p^k)`. The map is defined over the model's own
field `GF(p^k)`, not over `GF(p)`.

This elementary construction is stronger for this one-map question than
the previously discussed genus-at-most-5 result about *two independent*
maps. In particular, prime-field catalog models do admit degree-2 covers.
This does not impose a special CM condition.

## Ordinary binary models

For `E: y^2 + x*y = x^3 + a*x^2 + b`, require `b != 0` and compute
`d = sqrt(b) = b^(2^(m-1))` in its exact polynomial-basis field. Construct

`H: v^2 + u^2*v = u^7 + a*u^4 + d*u`,

with `(x,y)=(u^3,u*v+d)`.

The verifier checks `d^2=b` and the identity

`y^2+x*y-(x^3+a*x^2+b) = u^2 * (v^2+u^2*v-(u^7+a*u^4+d*u))`.

On `u != 0`, put `s=v/u^2`. Then

`s^2+s = u^3 + a + d/u^3`.

The two poles, at zero and infinity, have odd order 3 and nonzero leading
coefficients. They cannot cancel by an Artin-Schreier change of variable;
the quadratic extension is geometrically integral and separable. The
Artin-Schreier genus formula gives `2g+2=(3+1)+(3+1)=8`, hence **g=3**.
The affine model is smooth: the v derivative is `u^2`; at its only zero,
`u=0`, the u derivative is `d != 0`. In the infinity chart
`t=1/u, w=v/u^4`, the equation is
`w^2+t^2*w=t+a*t^4+d*t^7`, which is smooth at infinity.
The coordinate-line map has degree 3; the two quadratic function fields
give `[K(H):K(E)]=3`, also separable in characteristic 2.

This covers the catalog's ordinary binary models, including ECC2K-130.
It corrects any inference that the absence of a useful intermediate
subfield would prevent an ordinary same-field hyperelliptic cover.

### Additional genus-two family when b=1

For `E_a: y^2+x*y=x^3+a*x^2+1`, an additional same-field family is
`C_a: v^2+u^2*v=u^5+a*u^4+u^3+u`, with the degree-three map

`(x,y)=(u^3/(u+1)^2,(u*(u+1)*v+u^2+u+1)/(u+1)^3)`.

The Artin–Schreier poles have orders 3 and 1, giving genus two. Source
infinity and the points above u=1 map to O; (0,0) maps to (0,1).
The [construction report](../../research/binary_genus2_cover_20261014/REPORT.md)
gives the smoothness/degree proof, reduced Jacobian pullback, image inverse,
native checks for both pinned n=83 subgroups, and the partial Lean proof map.
Use [binary_genus2_check](../../tools/binary-genus2-cover/README.md) for that
execution. This separate entry point does not change the catalog constructor's
binary genus-three selection or its historical not-tested fields.

## Interpretation and scope

These elementary same-field constructions establish existence. This geometry
checker performs **no Weil descent to a smaller field** and no relation-solving
or discrete-log benchmark. Since 2026-12-07 it also runs an **executable
subgroup-transfer injectivity certificate** for the prime-field
`prime_quadratic_pullback_v1` family: for a row whose EC1 representation
declares a generator `G` and an odd subgroup order `r`, and whose model is
directly short Weierstrass (rows normalized from Montgomery or Edwards form
are excluded — the generator's coordinates live in the pre-normalization
model and coordinate transport is not implemented). A row may carry several
representations: the first one fully consistent with the row's model
(generator on the curve, `[r]G = O`) certifies. When no odd-order candidate
is consistent, the row stays `not_tested` and `subgroup_transfer_evidence`
records the declared-data inconsistency (`declared_subgroup_data_inconsistent`)
instead of failing the catalog. For a certified row the checker verifies
`[r]G = O`, the functorial identities `pi_* pi^* = [2]` and
`pi^* pi_* = 1 + deck_*`, and the non-triviality of `pi^*(G)` in
`Jac(C)(F_p)`, then records `subgroup_transfer` as
`tested_injective_odd_order` (modulus inside the deterministic
primality-proof range) or `tested_injective_odd_order_probable_field`
(modulus passed the 16-base strong Miller--Rabin screen with no compositeness
witness but lies outside that range; every group-theoretic conclusion is then
conditional on the modulus being prime — the same input-assumption convention
the `field_check` text already records for the cover geometry). The structured
witnesses, the primality receipt, and the premises are in each row's
`subgroup_transfer_evidence`. The order argument (`ord(pi^*(G)) = ord(G)` for
odd declared order) certifies the transfer map only: solving the transported
DLP in `Jac(C)(F_p)` remains the open cost question, and `dlp_advantage` and
the linkage graph's `subgroup_transport` fields remain `not_tested`/null. The
subfield-descent axis is settled for prime fields: GF(p) has no proper
subfield, so every verified same-field prime cover records
`subfield_descent: not_applicable_no_proper_subfield` (32,342 rows); binary
and extension covers keep `not_tested` because proper subfields exist there
and the route is untested. Existence carries no speedup or vulnerability
label. The
elliptic factor already accounts for part of the cover's Jacobian; its
existence alone does not establish cheaper computation there. The separate
`hyperelliptic-cover transfer` command evaluates induced maps within narrower
arithmetic boundaries; its results do not retroactively change the geometry
checker's status fields.

The separate generated
[`cover-transfer-assessments.json`](cover-transfer-assessments.json) v2 ledger
is a historical assessment bound to catalog commit
`728304718cb0ab6df70da620a908a5f76f175293`: 15,791 maps and 979 linked EC1
representations. It is not a classification of the current inventory below,
and later catalog additions inherit no transfer status from it. Current binary code has
general arbitrary-class pushforward and a structured CLI. Its separate
`transfer-catalog-export` path replays all live binary map rows and named EC1
generators into a hash-bound corpus while keeping annihilator checks distinct
from exact-order evidence. A separate GF(8) oracle now constructs its own
source group from 33,856 principal divisors, all 486 reduced classes, and 233
admissible graph places. It checks all 114,791,256 associativity triples, all
236,196 pushforward-additivity pairs, pullback and both composition identities,
and only then compares every class operation with production. A clean Rust
1.98 replay binds those checks to producer commit
`e0ae0fe5d09c0492a8b50600e88d0b9da68afef1`, its exact raw output, and a
wrapper-level resource receipt. This closes the independent source-law gate
for that one fixed fixture; signed standing, packaged replay, mutation
controls, and a catalog-wide independent oracle remain open. A separate `F_2`
control constructs all 20
source classes independently
from principal divisors, checks all 400 ordered sums and 8,000 associativity
triples, and verifies the independently implemented maps and both composition
identities before comparing with production. That exact tiny-field fixture is
additional independent evidence rather than the basis for the 486-class
result.
The bounded balanced backend handles direct short-Weierstrass quadratic-cover
maps, and their checked projective Montgomery compositions, over
deterministically proved prime fields in the complete `u64` domain and below
the strict Sorenson--Webster `psi_13` bound. It implements arbitrary
balanced-class pushforward, pullback, the deck action, and both degree-two
composition identities. Edwards exceptional-point charts, extension fields,
moduli without a deterministic proof, solver evidence, and every
computational-advantage claim remain unsupported or unassessed as applicable.

The Rust tests enumerate all affine cover points on every nonsingular
short Weierstrass model over F5, F7, F11 and F25 (`t^2 + 2`), on four
models over F125 (`t^3 + t + 1`) and on every ordinary model over F8; every
nonsingular model over F49 (`t^2 + 1`) verifies. Rabin's test over `GF(p)`
counts the monic irreducible polynomials of degrees 2, 3 and 4 over F5,
2 over F7, 4 over F2 and 3 over F3, against the necklace formula. They also reject singular/reducible inputs and altered maps,
coefficients, genus, degree and identity bindings, and replay the entire
catalog deterministically. Point enumeration checks the maps; the genus
and function-field degree arguments above establish the geometric claims.

## References

- Claus Diem, *Families of elliptic curves with genus 2 covers of degree 2*,
  [arXiv:math/0312413](https://arxiv.org/abs/math/0312413), background on
  genus-2 elliptic covers; the elementary pullback proof above is supplied here.
- Arsen Elkin and Rachel Pries, *Ekedahl-Oort strata of hyperelliptic curves
  in characteristic 2*, Algebra & Number Theory 7 (2013), 507-532,
  [doi:10.2140/ant.2013.7.507](https://doi.org/10.2140/ant.2013.7.507),
  Notation 1.1 and the displayed genus formula on page 508.
- Xavier Xarles, *Hyperelliptic curves covering an elliptic curve twice*,
  [arXiv:1303.4220](https://arxiv.org/abs/1303.4220), Corollary 3.
  This broader two-map theorem is context, not the verifier's algorithm.

## Montgomery and Edwards targets

For `B*y^2=x^3+A*x^2+x` in characteristic greater than three, require
`B*(A^2-4) != 0`. Put `s=A/3`, and use the short equation with
`a=(1-A^2/3)/B^2`, `b=(2*s^3-s)/B^3`. The map from short coordinates is
`x=B*X-s`, `y=B*Y`; its inverse is `X=(x+s)/B`, `Y=y/B`.
The checker verifies the coefficient identities explicitly.

For `a*x^2+y^2=1+d*x^2*y^2`, require `a*d*(a-d) != 0` and set
`A=2*(a+d)/(a-d)`, `B=4/(a-d)`. Montgomery coordinates `(u,w)` map to
`x=u/w`, `y=(u-1)/(u+1)`, with inverse `u=(1+y)/(1-y)`, `w=u/x`.
After clearing denominators, the Edwards equation has numerator
`u^2*(a*(u+1)^2-d*(u-1)^2)-4*u*w^2`, which vanishes by
`B*w^2=u^3+A*u^2+u` and the definitions of A and B.
For the scaled Edwards equation, divide x and y by nonzero c first;
this gives a=1 and the coefficient `d*c^4` in the unit-scale equation.

These are rational inverses, hence birational degree-one maps. They extend
uniquely to the smooth projective models; exceptional affine denominators do
not invalidate the cover. Certificates store both maps in `target_model_map`.
The polynomial cover first targets the short equation and then composes with
that map. Genus two and degree two are preserved. Small-field tests exhaust
all nonsingular parameter choices in characteristics 5, 7 and 11 and verify
the forward equations and inverse identities wherever affine formulas apply.

The transfer library now has a typed, everywhere-defined projective
Montgomery/short-Weierstrass isomorphism and composes it with the genus-two
pullback/pushforward API. Adapter tests exhaust point and projective-map
bijections for every smooth parameter choice over `p=5,7,11`, and an
independently coded group law checks one complete `p=11`, `A=3`, `B=2` model.
A complete composed `p=7` fixture checks all 12 Montgomery points, all 72
balanced classes, both compositions, and both homomorphism laws. The
standalone transfer command consumes and returns original
Montgomery coordinates, while the sweeper replays the composed constructor.
The six live Montgomery-normalized maps (seven named bindings) are all
outside the accepted deterministic prime-proof range, so this adds no live
supported binding. The Edwards charts likewise remain geometry evidence
rather than an end-to-end induced-map implementation.

The [standards importer](standards/README.md) expands the inventory, while
[`cover-links.yaml`](cover-links.yaml) supplies exact ICV1/EC1/HC1/CV1 links.
Pass `--links PATH` alongside custom registry/report paths. `--check` replays
both the report and the graph. An unresolved source import is recorded in
`standards/coverage.json` and is not evidence of cover nonexistence.

## Current 2026-11-30 source-bound certificate inventory

The two current certificate corpora retain 33,873 map records, 33,871 distinct
cover models, and 1,231 named EC1 bindings from the exact registry and cover
graph. A linked identity is not automatically a supported subgroup-transfer
certificate.

| Current profile | Maps | Named EC1 bindings |
| --- | ---: | ---: |
| Binary cubic | 176 | 147 |
| Direct odd prime field | 32,262 | 1,053 |
| Normalized odd prime field | 30 | 22 |
| Odd extension field | 1,405 | 9 |
| **Total** | **33,873** | **1,231** |

The exact-basis quadratic runtime admits 63 of the extension maps and two of
the nine named extension bindings. The other 1,342 maps and seven bindings
have degree greater than two and remain structured unsupported. The bounded
GF(5²)/GF(7²) independent oracle is still source/compile evidence rather than
a passed hosted oracle: a prior linked attempt was resource-aborted before its
test body. Same-implementation corpus replay does not close that obligation.

The current `odd-transfer-catalog` corpus contains all 33,697 odd maps and
1,084 named bindings. Its 25,956,782 canonical bytes have SHA-256
`5c03df41947a114a93ac5a1ca9b90dd3a2220d5861e3ad4c490885509d333254`.
It was generated from producer commit
`9500a033722e819c27e7fa55541225bb7070feb8` with framed source digest
`e413040eee307d08744fbefb3ef7a705a12899aa59943abcbafb07bfddd7f4cc`.
Its named partition is 818 supported, 258 proof-gated, seven higher-extension
unsupported, and one invalid target generator. Exact canonical replay returns
the expected incomplete status and exit `1`; its 2,641-byte
[`canonical receipt`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-canonical-replay-9500a033.json)
has SHA-256
`eb860cf6debd0e21e3d367f86ed7981bc2f3bc8df5b9613d8d9da19244e1f98e`.
The 32-file-plus-proof source replay exits `0`; its 798-byte
[`source receipt`](../../research/curve_transfer_infrastructure_20261118/odd-transfer-catalog-source-replay-9500a033.json)
has SHA-256
`e284830018bcd8b08fa7517c7426b93866db4b61eef70efa504f7702f0fda782`.

The current binary corpus is 495,590 bytes at SHA-256
`e67070928040d848b503954db224e6a0e708b77ddac6f428c2bdbd9a71e1f3c4`,
from producer `9500a033722e819c27e7fa55541225bb7070feb8`, with source digest
`50892e9496842d9c55e6b86ead4f4779a3bd6735c35376ccc0d93f0002dd0509`.
It retains all 176 binary rows: 144 maps carry 147 named bindings and 32 have
none. All 147 named records pass the recorded conditional transfer checks and
none fail. This does not by itself prove that each declared annihilator is the
exact subgroup order. Its 1,681-byte
[`canonical receipt`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-9500a033.json)
has SHA-256
`cf432476c02a5b75f94231da784db09b3d5f5ebb1ada1f6c7a371d054db3211f`,
and its 4,959-byte
[`source receipt`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-9500a033.json)
has SHA-256
`6d570a637e2c670108d35c910e2a1908f98725ea3405c066bbf6fe6be3d02222`.

These are local same-implementation and source-custody receipts, not an
independent divisor-map oracle or hosted package replay. The exact clean
producer executables were built with Rust 1.98.1 and
`--no-default-features`: `hyperelliptic-cover` is 26,639,304 bytes at SHA-256
`65bc396497bad1f5cd5f18f13acd3282efb78a819274f08f7c8ed7bb80048710`,
and `odd-transfer-catalog` is 25,468,240 bytes at SHA-256
`9bba5842f3dc9e2a09d6883f10241adc0be2e4090c274c7866b8a27be4a68a4a`.
Hosted default-feature replay remains an acceptance gate.

The immutable immediate source-custody predecessors are separate. The binary
producer `1f731506ba168593c0d51ec1d42faa51ee836ab7` used source digest
`3d4ee6e7cad7361d674c433da1b2b6c901c770c00d2e85e52e5b7ac111ac708b`
and emitted the 495,590-byte corpus at SHA-256
`8d8fb1de5ea139ee76fdb95878d4dd2670115508c34611ed8ff3bbfa3b06fcd1`;
its canonical/source receipt hashes were
`0f02058124b32cba4d388c265de2c3bef570545575c0861dd7f1d836bc7e3d3e`
and
`34e63daa526c5357d8733e4e475426204cfceede6db2ad953862974432fe9914`.
The odd producer `fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb` used source digest
`427d025fa7767d41ea2869874cdb5c28288a868c2df9145002625fc17e866a78`
and emitted the 25,956,782-byte corpus at SHA-256
`90817ceffb24c9ab1e55f2529196d6864e01c1cf2d468e5c47ad860572d54b2b`;
its canonical/source receipt hashes were
`1aee743a25725b0374909346c2c6246910e15e076dcb4f09248355db969772f9`
and
`5889d3a64c7154f2ce0ef6dd6dec0f01ba2cb486b486fcaa7734bc47dcde0607`.
For each family, removing the `producer` object leaves the predecessor and
current corpus byte-identical. Only producer/source-custody metadata changed;
the map inventories, certificates, named-binding partitions, and arithmetic
dispositions did not. [pcc:unverified]

The package-head `801f034025306ef71ae13cb9356dd8584a1659c7` artifacts remain the
older metadata-only predecessors. They bound registry SHA-256
`2e927513f51802827ee918068a71462b86ef07601e8f236b987508b2eb2195f0`
and cover-graph SHA-256
`13273d6361fa6166cef3ef1690639e747e99a65674dba90bbfb4d4672039f348`.
The binary corpus/canonical/source hashes were respectively
`35b15eac1b4bbd0e74fe4ef013de39565b66de20bd667cf23d4ffc5f31344bfa`,
`b9ae6839a23b94a6ad524bd4b76c46d9e0b76da15eb0f89647bf47c4164130a3`,
and
`44b322e2c93af7fcb32749a448a11d7413d584008e484d338eb292f2c10cd665`;
the odd corpus/canonical hashes were
`3bbf098df06ab8dc9d3604dbce0e1d629a47cb9b7a97889d92bb47df80ee7485`
and
`0979d85a5be31a62bcbe7d5178dace2b7d0537895f3eeff3bcc28b95a29f3076`,
while the odd source receipt remains
`5889d3a64c7154f2ce0ef6dd6dec0f01ba2cb486b486fcaa7734bc47dcde0607`.
The current and immediate source-custody predecessor artifacts bind registry
`57bb99abf09a4e7b3f4cba00eac88cbca7524123c0bc0426d98b92a396f41885`
and cover graph
`32afa6661999572587a695fe7659207cc24961135b15c838fe7da8d76a963b29`.
That older historical transition changed only those input metadata digests.
[pcc:unverified]

The still earlier binary predecessor from producer
`fcd3eb16b813e8c32ca56bcdd51281b14aad3dbb` remains historical: its
495,590-byte corpus has SHA-256
`f13ba7aeca4735bc8d9d88ae9adb82e5fc3f2a8bcf353f111892bda0a675992a`
and source digest
`dd095205672b78b21e451a431ebd921870cdc0a0db44cab61e26b190bf30b3e4`;
the retained canonical/source receipts are
[`binary-transfer-catalog-canonical-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-canonical-replay-fcd3eb16.json)
and
[`binary-transfer-catalog-source-replay-fcd3eb16.json`](../../research/curve_transfer_infrastructure_20261118/binary-transfer-catalog-source-replay-fcd3eb16.json).
That binary record does not supersede the separate odd use of `fcd3eb16` as
the immediate odd source-custody predecessor.

### Historical 2026-11-18 inventory

At the frozen 2026-11-18 snapshot, the graph bound 22,417 registry models to
22,417 maps and 22,415 distinct cover models, with 1,090 linked EC1
representations:

| Historical profile | Maps | Linked EC1 representations |
| --- | ---: | ---: |
| Binary cubic | 174 | 150 |
| Direct odd prime field | 20,808 | 909 |
| Normalized odd prime field | 30 | 22 |
| Odd extension field | 1,405 | 9 |
| **Total** | **22,417** | **1,090** |

The historical 17,879,292-byte odd corpus at SHA-256
`1ecfabcdaecc3e00d78ab2ce7eebeb94607e1c2c224f261fb5718a4f53b65268`
came from producer `8c94831426fa35040fa7b38b1379299bf6e6d957`, with framed source
digest `a5412b92e5e027b281d79c541cc34df130e16d9c71a7034f2065c6e181d8b3ef`
over 29 files. It retained 22,243 odd maps, 940 named bindings, and partition
675 supported, 240 proof-gated, 15 unsupported Edwards, nine unsupported
extension, and one invalid target generator. The still earlier 17,879,352-byte
`7c60fc…` corpus from producer `e0ae0fe5…`, with partition 675/233/22/9/1,
also remains immutable historical evidence. The historical binary corpus had
174 maps and 150 bindings on 147 maps, with 27 maps carrying no named input.

All graph `subgroup_transport` fields remain `not_tested` with null evidence.
The historical [2026-10-22 catalog refresh](../../research/quadratic_twist_evidence_20261021/reports/catalog-20261022/README.md)
and dated transfer assessment retain their original populations; neither is
silently relabelled as current evidence. Geometry coverage, map code,
named-generator replay, exact-order evidence, and independent arithmetic are
separate facts. None of these corpora establishes an index-calculus solver,
key recovery, scaling support, or a computational advantage.
