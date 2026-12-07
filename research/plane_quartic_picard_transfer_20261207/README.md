# Plane-quartic Picard transfer assessment

This lane implements one explicit, bounded non-hyperelliptic genus-three
transfer family. It is not a search for every higher-genus representation of
an elliptic curve and is not a Jacobian index-calculus solver.

## Source and theorem boundary

The original genus-at-most-five statement is already audited in
[`hyperelliptic_cover_theorem_audit_20261128`](../hyperelliptic_cover_theorem_audit_20261128/README.md).
The exact primary source is Xavier Xarles, *Hyperelliptic curves covering an
elliptic curve twice*, arXiv:1303.4220v1, Corollary 3. It gives, over any field
of characteristic other than two or three, a hyperelliptic curve of genus at
most five with **two independent maps** to the elliptic curve, all over the
same field. It is not the genus-one identity interpretation. For one
higher-genus map, the elementary genus-two quadratic pullback described in
that audit is already enough when its squarefreeness condition holds.

The audited hypotheses are exact: `K` is any field of characteristic other
than two or three, and the conclusion needs no field extension, although the
proof may identify quadratic twists after extending scalars. The displayed
generic `j != 0,1728` family is constructive, has genus five, and has two
separable degree-three maps. The exceptional `j` cases are existence by cited
genus-two results rather than a uniform executable formula; their map degrees
are not supplied in the audited note. A `K`-rational point on the source is
neither assumed nor guaranteed.

The family here is different. For a smooth short-Weierstrass curve

```text
E: y^2 = x^3 + a*x + b,
```

it uses

```text
C: V^4 = X^3*Z + a*X*Z^3 + b*Z^4.
```

This is an elementary Kummer construction. Bardelli--Del Centina,
*Bielliptic curves of genus three: canonical models and moduli space*,
Indagationes Mathematicae 10(2) (1999), 183--190,
DOI `10.1016/S0019-3577(99)80015-9`, is background for genus-three
bielliptic canonical models. Mumford, *Prym Varieties I* (1974), is standard
background for norm/Prym operators. Neither reference is presented as the
source of this finite-field formula.

## Historical implementation boundary

The audits in
[`hyperelliptic_cover_infrastructure_20261006`](../hyperelliptic_cover_infrastructure_20261006/README.md)
and
[`cover_transfer_assessment_20261013`](../cover_transfer_assessment_20261013/README.md)
record that crypto PR #1389 and cryptanalysis PR #290 implemented a genus-three
non-hyperelliptic plane-quartic experiment with line sections and elliptic norm
projection. Their passing tests do not establish a hyperelliptic construction,
canonical full Picard/Jacobian arithmetic, arbitrary divisor-class transfer,
or a Jacobian index-calculus solver. That diagnostic remains separately named
in the capability inventory.

## Geometry contract

Use coordinates `[X:V:Z]` and

```text
F = V^4 - X^3*Z - a*X*Z^3 - b*Z^4.
```

The exact-family smoothness derivation starts from the target discriminant
condition `4*a^3 + 27*b^2 != 0`, which makes the affine singularity equations
equivalent to a repeated root of the target cubic. At the unique point at
infinity `P0=[1:0:0]`, `F_Z(P0)=-1`. Together with the backend smoothness
check, this establishes smoothness for a supported source. A smooth plane
quartic has genus three and is non-hyperelliptic. This derivation is not
presented as an independent geometry oracle.

Away from infinity the map is

```text
[X:V:Z] |-> [X*Z : V^2 : Z^2].
```

That homogeneous tuple is `[0:0:0]` at `P0`; it is a rational formula, not a
globally basepoint-free tuple. The finite morphism extends with `P0 |-> O_E`.
In the chart `X=1`, write `w=V/X` and `z=Z/X`. The equation gives
`z=w^4+...`, while the target parameter `t=-x/y=-z/w^2` has valuation two.
This is the required infinity witness and shows ramification index two. The
function-field extension `y=V^2` is separable quadratic in the supported odd
characteristic.

## Implemented bounded path

[`plane_quartic_transfer.rs`](../../src/cryptanalysis/plane_quartic_transfer.rs)
accepts canonical direct short-Weierstrass coefficients over primes admitted
by the deterministic gate, with `3 < p < 2^31`. Characteristic two,
characteristic three, extension fields,
normalized target models, and primes outside the backend bound are structured
unsupported at the sweep boundary; malformed, noncanonical, composite, or
singular inputs are rejected rather than turned into search failures.

The adapter constructs the exact source model and binds the existing
`plane_quartic_pic` canonical `Pic^0(C)` backend. It exposes zero, canonical
equality, addition, negation, subtraction, scalar multiplication, source-point
classes, and deck action. Point-class pullback is defined scheme-theoretically
for split, nonsplit, ramified, and infinity fibres. Pushforward is implemented
only when exact pullback or rational-source-point provenance is retained;
arbitrary canonical classes return
`divisor_support_decoder_not_implemented`.

The sweep accepts one deterministic attempt for this fixed family. A registry
subgroup is assessed only after its EC1 representation is bound to the exact
prime field and direct target coefficients. An exact odd order is factored and
checked on both the target generator and its pulled-back Picard class. The
reported `pi_* pi^*=[2]` check replays retained provenance and is not the open
production-independent divisor-map oracle.

Accepted candidates contain content-addressed internal source, Picard, and map
records, exact target links, explicit monomial and coordinate order, infinity
behavior, implementation-source digests, and distinct capability statuses.
The source is non-hyperelliptic, so these records explicitly decline HC1/CV1
promotion rather than fabricating entries in hyperelliptic schemas.

## Reproducible local evidence

The cleared homogeneous substitution is recorded by
[`identity-certificate.json`](identity-certificate.json), identity
`IDC1h3ecc1247f9280be3`. Its null proof payload and 32 seeded evaluations over
the checker's `2^61-1` field make it reproducible probabilistic identity
checking, not a formal polynomial proof and not an independent divisor-map
certificate. The committed certificate replay test passed `1/1`.

The deterministic fixture consists of
[`f5-sweep-request.json`](f5-sweep-request.json),
[`f5-sweep-result.json`](f5-sweep-result.json), and
[`f5-sweep-verification.json`](f5-sweep-verification.json). It resolves the
exact `F_5` target to `ICV1:fp-5:0:6:0:unk:unk:r:0388b21e05d1` and
`EC1P3Cfphe20cb33f3186`. The retained candidate map has SHA-256 identifier
`7d83334a…2092c2`; the linked JSON preserves the complete content-addressed
URN. The exact order-three generator replays successfully within the
provenance and oracle boundaries above. Deterministic replay reports canonical
result SHA-256
`59402cba…2afc6`, with the complete digest in the verification record.

Local validation passed:

- `10/10` isolated adapter tests, including split, nonsplit, ramified,
  exceptional, shared-support, mutation, composite-order-nine, and negative
  exact-order cases;
- `35/35` `curve-transfer-sweep` binary tests;
- targeted Rust formatting for every changed Rust source;
- capability replay with four integrated families and eight total rows; and
- standalone binary construction, F5 sweep, and exact verification without
  `cargo run`.

The native audit-plan verifier accepts the new `WS2-D12` inventory binding,
artifact digest, and `plan_uid`; the whole command remains red only on the two
pre-existing `origin/main` digest mismatches for `WS2-D1` and `WS2-D9`. A
release-profile all-library test compile was resource-stopped before test
execution near 16 GiB resident memory; an earlier debug all-library compile
was also stopped before execution after the source changed. Neither attempt is
reported as a test pass.

Implementation PR #7181 final head:

```text
7a792341faa4eb76f87643f022b3236cd58b2b70
```

It auto-merged as:

```text
4861e4417a21496bf81b19bc33e3cfcb13aa81f4
```

That happened before all required checks settled. Hosted transfer replay,
corpus, validation, PCC, Rust check, formatting, scope, parity, software,
size, and related checks passed. The suite was not green: `artifacts`
rejected the original 129,085-byte
`evidence-flow.png`, while `clippy (crypto)` failed on inherited unrelated
debt in `cy_smooth.rs`, `lmfdb_isogeny_audit.rs`, and
`cynthia_smooth_count.rs`. The repository-wide `smoke` job later passed in
19m43s. Consequently, neither a clean required-CI receipt nor a fresh
packaged-release receipt is claimed. Closeout PR #7194 compressed the image
without changing its dimensions and carried the inherited lint repairs, but
repository automation auto-merged it as `e52d3d1903` while final custody
validation was still in progress. Draft successor PR #7205 carries the
resulting deterministic fixture refresh and final package replay.

On intermediate closeout head `7a8a498a1c`, manually dispatched Rust-lint run
`47926037302` passed both maintained Clippy jobs. Release dry run
`47926040667` built and smoke-started the Rust binaries, including
`curve-transfer-sweep`, then stopped before archive staging when two inherited
producer-source tests rejected current-worktree digest drift. That partial run
is not a fresh package receipt. The fresh standalone replay also exposed a
custody-only fixture change: the adapter source digest is now
`875b88dc…339a7`, so the result was refreshed without any arithmetic change
and its canonical verification digest is now `59402cba…2afc6`.

## Evidence states

The lane-specific non-authoritative work plan is
[`PLAN.mock.json`](PLAN.mock.json). The code and local receipts distinguish:

- theorem-backed existence of the mathematical family;
- explicit construction for one supported input;
- checked geometry and map identity;
- executed Picard arithmetic and composition identities;
- named-subgroup preservation;
- independent divisor-map replay; and
- solver or performance evidence.

No state implies the next one. Bounded constructor failure is never evidence
of nonexistence. The norm and anti-invariant maps are operators satisfying
`N^2=2N`, `A^2=2A`, `NA=0`, and `N+A=2`; they are not idempotent projectors
without justified division by two.

![Implemented and gated evidence flow](evidence-flow.png)

The editable source is [`evidence-flow.dot`](evidence-flow.dot). Solid green
map edges are implemented only on the domains printed beside them. Dashed
edges name unsupported or separate work; they are not inferred capabilities.

The canonical performance and catalog-promotion graphs were checked and left
unchanged: this lane makes neither a benchmark comparison nor an official
catalog-promotion claim.
