# Degree311 endpoint: public Round72 transport and extraction controls

Prospective bounded synthetic study, 2026-11-30. The preceding quadratic bridge
qualified the actual R_6S shift, but its public --transport interface and the
source/codomain extraction experiment were not executed. This study exercises
that interface and compares actual solver witnesses, recovered scalars and costs.
It does not assume that a compatible isogeny improves the extractor.

## Frozen question and alternatives

H1: transporting all four public points preserves the selected bounded witness
sets, statuses and recovered scalars. A lost/gained witness, scalar mismatch or
failed original-point verification falsifies this compatibility claim.
H2: the same solver arm has an unchanged operation ledger at the endpoint;
transport then adds positive measured work at this boundary. A changed ledger
falsifies the unchanged-ledger claim and must be reported, not normalized away.
Surface polynomial hashes are expected to depend on the curve and are not a
cross-curve invariant. No timing ratio or asymptotic improvement is the target.

Use standard P192 and the actual Round54 R_6S over Fp[W]/(W²+1). The degree311
kernel certificate and evaluator are supplied, frozen inputs. Preserve the
source curve and generator for final scalar verification. Full-order extraction
and a coordinate-driven method for selecting useful public labels remain open.

## Exact fixed matrix

Use coverage257, width16. The witness interval is 0 <= j < 257. Generate exactly
nine public-input fixtures outside the solver:

- U=G, alpha=1,beta=0, with k=(t-1)/t modulo r, t in {16,17,256,257}.
- U=G+Q, alpha=1,beta=1 (s=2 in U=G-Q+[s]Q), with
  k=(t-1)/(t+1) modulo r, the same four t values.
- Q=[2]G,U=G-Q,alpha=1,beta=-1: witness j=1 has zero extraction denominator.

Save private fixture answers in a separate file; neither public input nor
transport/solver arguments may contain k. For each fixture run the unchanged
bridge --transport, then all four unchanged extractor --solve arms on both
source and codomain input: nine transports and 72 solver outputs. Each arm and
endpoint is predicted to produce six recovered, two no_hit, one zero_denominator.
The outside-prefix witness257 is retained as a no-hit control, not removed.
For the third fixture every witness is expected to be rejected, not returned
as a scalar. The native verifier must compare the actual witness indices.

## Accounting

Each --transport invocation reconstructs and qualifies its map. Retain all nine
setup receipts; do not amortize them into one map build. Each call maps G,Q,P,U
separately, including duplicate coordinates. Retain all field-call counts,
point-evaluation durations, map setup, source guards, target guards, import and
whole-process resources. Guard/group internals without primitive counters remain
opaque, with their timed boundary explicit; never turn elapsed time into GAE.

Retain every solver stage ledger. Independently recheck every recovered scalar
against original G,Q in the native comparator and count its group calls and
time. Fixture synthesis is separately labelled known-answer construction, not
included in a solver's target interval. Report shared/setup, per-target transport,
solver extraction and final verification as distinct boundaries. There is no
complete cold ECDLP price or matched-rho performance claim in this study.

## Execution, controls and custody

Before complete fixture generation or any scientific command, publish the native
driver, wrapper and protocol, freeze their dependencies and a separately copied
immutable executable, and verify remote Git bytes. Compilation and code review
are the only pre-publication development work. Use the existing explicit local
execution and local/Git custody authorization; no S3 admission is asserted.
Run commands on CPU0 with 120-second deadline and 2-GiB virtual-memory cap each.
Any failure stops the schedule and is retained. No unchanged retry for a pass.
There is no dedicated occupancy monitor or A/A timing-comparison design.

A thin shell wrapper plus native wait4 recorder records exact argv, stdout, stderr, exit and external
resource observations for each command. The native comparator re-executes eight solver results per case as separate
qualification work, and computes both complete bounded witness sets by a
counted recurrence (513 group additions per endpoint). It then binds inputs,
outputs and public transport receipts by hashes, checks the complete matrix and
expected statuses, compares both curves and all four arms, and verifies original
G,Q. Its output preserves per-fixture and aggregate ledgers without equating
unlike units. Raw archives preserve every command, output and failure.

Rebuild the driver, bridge and extractor at O2 from the frozen sources. Repeat
all nine transports and 72 standalone --solve calls prospectively as fresh-source
replay. The solver's old --check does not support standalone --solve output;
use the new native comparison and require equality of every semantic result
field on the same endpoint/arm, including its surface hash and exact costs.
Exclude only explicitly enumerated duration/RSS observations. Report shared
arithmetic honestly: this is not independent arithmetic replication.

Four deliberately modified copies must reject: changed output coordinate,
changed solver cost, changed recovered scalar, and removed case. Keep exact
mutation and rejection evidence. Source/hash mismatches must also reject; never
silently refresh the pre-call manifest. All source files in the preceding studies
remain unchanged, including their frozen manifests and historical reports.

## Sources checked and constraints

- ../p192_degree311_quadratic_bridge_20261130/bridge.cpp and RESULTS.md:
  qualified signed Fp2 evaluation, exact public schema, per-call setup receipts.
- ../p192_round72_tail_multipoint_20261130/extractor.cpp, row_evaluator.inc,
  experiments.inc and PROTOCOL.md: four arms, interval semantics, scalar formula,
  original coordinate-only input and standalone CLI limitations.
- ../cm-isogeny-attack-20261107/round54-p192/P192-shift.json: actual R_6S.
- ../p192_fp5_velu_20261129/replay/replay.cpp and its existing Vélu/Sage references:
  field/group arithmetic and supplied kernel reconstruction. This experiment
  reuses these evaluated maps; it asserts no new isogeny formula or novelty.

The research-kb wrapper and Conductor were unavailable in this runtime; the
preceding source review and the concrete paths above are the fallback. The prior
CM reconciliation still applies: kernel Frobenius order5 is not a five-edge
ideal-class return. Only one constructed horizontal endpoint is tested here.
