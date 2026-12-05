# Fp5 kernel-pole and signed-coordinate qualification

Tracking PR [6134](https://github.com/isogeny-labs/crypto/pull/6134) registered
this scope before implementation and merged before source publication. No
scientific mode has run. Reuse the existing signed jet evaluator unchanged;
attach its certified rational map to the already reconstructed Fp5 source.

## Question and fixed coordinates

Does the existing field-generic signed evaluator correctly handle every nonzero
point in the supplied degree-311 kernel, including its nonrational-x pole branch,
and the selected signed nonkernel cosets? Retain exact costs even if the four-jet
pole path costs more than denominator-only evaluation. This is coordinate
qualification, not a new algorithm or a full-order ECDLP extraction test.

P-192 is EC1P192Cp192h20829656e5e9. Use the exact retained prime
6277101735386680763835789423207666416083908700390324961279, subgroup order
6277101735386680763835789423176059013767194773182842284081, a=p−3, standard b
and standard generator G. Fp5 uses T^5−T−8. Reconstruct the supplied kernel
K_j=[j]K for j=1,…,310 with the unchanged native P192Setup. Do not discover or
replace the kernel, generate an unknown target or edit an earlier fixture.

Inputs are the complete saved files:

- `../p192_fp5_velu_20261129/runs/local-20261129T1954Z/result.json`, SHA256
  `d805fd0a3622d05bcb5a661f01fff412eefbf1a8d266b0680b6daac3438d1183`;
- `../p192_fp5_velu_20261129/basefield/local-20261129-a/result.json`, SHA256
  `b58aef592d824ad512826d7e0b79240869fad180bd16c4dd237f6d613d6f5b60`.

The source reconstructs all 310 kernel points, compares saved coordinates and
D/N/M coefficients, checks irreducibility and the normalized map identity, and
retains the inherited Fp2 bridge setup even though this suite uses Fp5. That
work is part of the cold setup, not removed from its resources. Kernel discovery
is not performed or priced. Constructor/field/group internal arithmetic remains
opaque where the inherited code is uninstrumented.

The exact ordered roster contains 323 main inputs:

1. K_1,…,K_310, covering both signs of all 155 nonzero kernel x-coordinates;
2. infinity, G and −G;
3. G+K_j and −(G+K_j), in that order, for j=1,2,17,155,310.

Require unique complete input encodings. Every K_j and selected coset must have
nonrational x and dispatch through extension_jet. Expected main arm counts are
320 extension_jet and three base_x. Kernel inputs must return infinity with
D=0 and no inverse. Infinity is not classified as a finite pole. Nonkernel inputs
must remain finite with nonzero D. Selected cosets should map to the appropriate
signed image of G; this verifies the quotient relation on these coordinates,
not arbitrary-point completeness or a scalar selector.

## Three explicit evaluation paths and charged controls

Each main input receives one unchanged jet evaluation, one generic signed D/N/M
evaluation, and one separately counted direct full-kernel Vélu evaluation.
Compare complete x and y coordinates, denominator and pole classification.
The direct implementation follows the retained formula but counts actual source
and target membership calls, kernel lookup equality checks, group additions and
outside-group field additions/subtractions. Its kernel lookup stops at its first
match; charge those varying equality counts. Its pole/infinity return has only
the source membership call, whereas the guarded candidate also checks its
infinity output. Keep those guard boundaries explicit.

Finite direct evaluation has 310 group-add calls and separate coordinate
accumulation work; arithmetic inside those group calls remains opaque. Candidate
and generic counts are Field API invocations, not a machine-independent price.
The expected jet pole core has 620 multiplies, 620 additions, zero inverses and
156 coefficient conversions; the generic denominator-only reference avoids
forming the unused higher jets. Predictions must remain distinct from measured
outputs. Constant multiplications on finite rows are a subset of total multiply
calls. No base-field/extension/group/FLINT units are merged.

Count construction, negation, membership, coordinate equality and coset/signed
qualification outside the evaluator. Signed qualification parses saved full-width
point encodings; those parse/allocation internals are opaque and included in its
duration/resources, alongside preflight parsing. Retain the inherited setup duration and
opaque invocation boundary. Every repeat, generic reference, direct reference,
control and checker suite is additional work, with no inferred amortization.

Five live controls are separate from the 323 main inputs:

- a coefficient at index 4 at least p, rejected as noncanonical;
- an infinity flag carrying coordinates, rejected as malformed;
- an altered ordinate, with an explicit off-curve check and rejection;
- the wrong derivative sign on G+K_1: still on the codomain, but the nontrivial
  signed negative of the correct reference and rejected by exact equality;
- wrong-derivative evaluation on K_1, rejected because that control needs a
  finite nonpole input.

Keep construction/verification work and actual rejected invocations. A rejected
call whose internal counters are unavailable has opaque pre-exception work,
not zero work. The wrong-derivative candidate has its own ledger and is excluded from main
arm totals. Its generic reference is explicitly reused from the saved positive
G+K_1 row, with zero additional generic/direct invocations; that earlier reference
remains fully charged. Do not count a repeated evaluation that was not made.

## Native fresh qualification and corruptions

Use native C++ scientific implementation, harness and checker only. Python may
record metadata and draw recorded values. The existing evaluator and both
predecessor source files stay byte-identical. Generate an adapter by changing
exactly the outer main name; record both original and generated hashes and
refuse to overwrite a changed generated adapter.

A strict comparison checks exact root and nested schemas, input/source hash maps,
check/ledger rosters, row identities, all 323 unique ordered coordinates and all
mathematical/counter values. It reconstructs one complete fresh suite and retains
that full report as checker_recomputation, then qualifies both supplied records
against it. This is a complete additional suite, not a free equality check.
Structural failures may reject earlier; retain partial checker results/costs and
label unavailable pre-exception work. Only explicitly listed duration/RSS
observations may be excluded. Shared arithmetic is not independent arithmetic
replication, even though direct Vélu and jets use different formulas.

Require nine corrupted-record rejections, each exit 1 with retained reason:
pole-output, pole-flag, pole-cost, missing-ledger, omitted-check, omitted-hash,
omitted-row, duplicate-row and signed-output. Incomplete/common-mode controls
must compare corrupted copies with themselves, so matching omissions do not
qualify. Cost and signed-output corruptions may compare to the fresh result.
Mutation creation must preserve its own validation work; every comparator
recomputation actually performed is retained and charged.

The original schedule has one complete p192 command. The fresh schedule has
21 commands: one O2 build, one p192 suite, one full comparison, nine mutations
and nine required rejections. The latter nine exits are 1; all other command
exits are 0. The wrapper itself must exit 0 only if the complete schedule passes.
Every command uses CPU 0, 180 seconds and 2 GiB virtual memory under the user's
existing local native authorization. Retain command argv, exit, stdout/stderr,
wait4 CPU/wall/RSS, UTC stamps and pre/post manifests, even after a failure.

## Publication, evidence and limits

Review and compile without scientific modes, freeze source/protocol/inputs,
immutable binaries, generated adapter and runtime/header dependencies, publish
and verify remote Git blobs, then initialize a clean-source record. No scientific
mode precedes custody. Existing local/Git custody applies; no S3 or L2 admission.
Use exclusive output directories. Preserve unsuccessful development and runs;
a scientific source repair needs a new freeze, record and output identity.
Never alter a closed record or predecessor bytes to make a check pass.

Any signed-coordinate mismatch, false pole, accepted malformed input, missing
row/ledger, mutation acceptance, resource breach or hash mismatch fails this
fixed component. A passed suite covers the supplied kernel and selected cosets
only. The remaining Round72 full-order index localization and coordinate-derived
point-descending invariant are separate obligations. Neither kernel correctness
nor a known coset relation establishes them.

## Sources checked before implementation

KB MCP is absent; `scripts/research-kb status` reports no executable. Conductor
is absent. The explicit fallback is these retained sources and primary papers:

- `../p192_degree311_signed_extension_jet_20261130/dispatch.cpp`: field-generic
  signed jets, guards and unexecuted Fp5-pole branch; SHA256
  `453b9a0f2375d86d56b1f6165b53996659d0b344a0581de5aba79e558e2cbd21`.
- `../p192_degree311_quadratic_bridge_20261130/bridge.cpp`: complete supplied
  kernel setup and generic signed rational evaluator; SHA256
  `e231cdb8948afb60ed1c7b2914818a311c21df9a334c4a55ac66e0e12f8cb8b3`.
- `../p192_fp5_velu_20261129/replay/replay.cpp`: arbitrary-extension native
  arithmetic, exact kernel reconstruction and direct Vélu; SHA256
  `f25065903f7cf3ade39ee91d4048418eae2ea45c3087a4905ff0428a1e03f80d`.
- [Bostan–Morain–Salvy–Schost, §4.1 Proposition 4.1](https://cs.uwaterloo.ca/~eschost/publications/BoMoSaSc06.pdf):
  normalized ordinate yR′(x), with their full denominator equal to our D².
- [Banegas–Gilchrist–Le Dévéhat–Smith, §§2 and 5.2](https://arxiv.org/pdf/2306.16072):
  rational evaluation with extension kernels. The norm shortcut on page 14 is
  explicitly for base-field evaluation inputs; do not apply that cost claim to
  arbitrary nonrational Fp5 x-coordinates.

This source review supports reusing the signed map and testing its missing
branch. It does not supply a new CM selector, five-edge ideal-class cycle,
quotient-walk mixing result or asymptotic improvement.

The exact comparison exclusions are setup_duration, attachment_duration,
jet_setup_duration, construction_duration, evaluation_duration,
qualification_duration, controls_duration, total_duration and max_rss_kib.
No mathematical field, ledger, source/input identity or mandatory check is
excluded. Structural and coordinate preflight may reject a corrupt artifact
before full checker recomputation; that boundary remains explicit in its receipt.
