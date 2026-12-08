# Base-x dispatch and transported carrier coordinates qualified

The new dispatcher matched the frozen generic evaluator throughout all three
fixed native modes. Fresh O2 runs reproduced every semantic field, and all eight
corrupted-result controls rejected. These are coordinate and operation-call
results; timings are descriptive and are not compared.

| Executed scope | Native outcome |
|---|---|
| Complete F49 source curve | 48 points, each evaluated with its negative; 24 base-x and 72 generic candidate calls; both finite kernel poles retained |
| P-192 coordinate panel | 45 candidate calls: 35 base-x including infinity, 10 generic; 28 rational signed fixtures, actual R_6S ±, six signed translations and two explicit reference calls |
| Actual transported carrier | Five base-x map calls; five exact scalar-image equalities; source and target matrix actions agree; ten signed points distinct on each curve |
| Replay and corruptions | Three fresh O2 modes and three semantic comparisons pass; four one-sided and four common-mode mutations reject |

The P-192 extra calls are the generator and a retained translation-shift
reference. They are included in 45, not amortized away. Every candidate call
has a separately recorded generic reference. The 28 rational fixtures also
retain their frozen-base reference outputs. Toy direct Vélu executes exactly
96 calls and stores both signed outputs. Repeated points remain explicit.

## Actual quadratic shift and costs

The actual R_6S image remains exactly

    x = 6168555544950184242414887816822496365669938290006818532407
    y = 71028849706025484652655211142082701546645073944500622021 W,
    W^2 = -1.

The dispatcher preserves the sign by scaling the supplied full ordinate; it
never recovers y with a square root. The five nonzero translated-shift indices
{-3,-1,1,2,5}, with both signs, use the unchanged generic fallback. The j=0
translations and actual R_6S use base_x.

| Actual R_6S boundary | Native count |
|---|---:|
| Base-core multiplication calls | 938 |
| Base-core addition calls | 934 |
| Base inversion calls | 1 |
| Included Horner steps / polynomial evaluations | 934 / 3 |
| Extension-by-base ordinate scaling | 1 |
| Coefficient products inside scaling | 2 |
| Source guard: extension-capable multiply / add calls | 4 / 2 |
| Target guard: extension-capable multiply / add calls | 4 / 2 |
| Generic reference, guards included: extension-capable multiply / add / inverse calls | 947 / 938 / 1 |

These rows use different call boundaries. They are not equal-cost operations
and do not define a speed ratio or GAE total. Scaling charges both stored
coefficients, including the zero constant coefficient. GMP reductions,
inversion internals, allocation and uninstrumented field/group internals remain
opaque. Source and target canonical/membership guards remain in every branch.
Infinity and both toy poles retain their distinct ledgers.

## Coordinate CM/E4 continuation

Using the saved order-five mu, the native test constructs P_i=[mu^i]G and
Y_i=phi(P_i), i=0..4. Independently constructed Z_i=[mu^i]phi(G) equal every
Y_i in full signed coordinates. Both source and target companion actions
C(v0,v1,v2,v3)=(v1,v2,v3,-v0-v1-v2-v3) equal the next four orbit points.
The ten signed orbit points are distinct on each curve.

An on-curve output-y sign flip and changed final matrix-row sign are detected.
The actual computed [r]R_6S is nonzero, so R_6S is rejected as an r-subgroup
carrier input. That fact is computed on coordinates; it is not inferred from
a missing earlier subgroup assertion.

| Carrier qualification boundary | Scalar calls | Group-add calls | Negations |
|---|---:|---:|---:|
| Source scalar construction | 4 | 1,148 | 0 |
| Codomain scalar construction | 4 | 1,148 | 0 |
| Source five-point subgroup checks | 5 | 1,670 | 0 |
| Codomain five-point subgroup checks | 5 | 1,670 | 0 |
| Source matrix action | 0 | 3 | 1 |
| Codomain matrix action | 0 | 3 | 1 |
| Actual R_6S subgroup control | 1 | 334 | 0 |

Signed-distinct controls separately use ten negations. The sign/matrix mutation
controls use three group additions, one negation and two membership calls.
All are qualification work. The result transports the carrier into E'^4; it
does not construct a same-curve return or replace scalar multiplication with
a cheap CM action. The kernel's Frobenius order five is not a five-edge class
cycle. Earlier CM class-group evidence retains its stated provenance and scope.

## Setup, verification and opaque work

Each original P-192 mode independently reconstructs the full Fp5 kernel/map,
checks coefficient descent/normalization and constructs the quadratic evaluator.
Thus there are two P-192 setup receipts in the original schedule and two in
fresh replay, plus separate toy setup. No setup is amortized across modes.
Discovery of the supplied kernel is unperformed and unpriced.

Per-call candidate and generic-reference ledgers remain in the raw JSON.
P-192 raw qualification separately records 28 frozen-base evaluations; six
source and six target scalar calls; six additions on each curve; seven source
and six target negations; and explicit malformed/map/field control invocations.
Their uninstrumented internals, setup and serialization remain opaque rather
than being assigned zero cost. The native carrier group wrapper counts group
additions inside scalar multiplication, with field internals still opaque.

Native wait4 receipts include each exact argv, exit, wall/user/system CPU and
peak RSS, including timeout/taskset overhead. Original wrapper time was 1.020 s;
fresh qualification was 27.320 s including compilation. These two outer durations
are recorded in benchmark record1749Z commands; native receipts separately retain
per-command resources. No dedicated occupancy
monitor, A/A timing admission, external speed comparison, S-score or L2 admission
was used. The existing local/Git custody authorization applies; artifact-store
migration remains unavailable with InvalidAccessKeyId.

## Qualification and reproducibility

Source [PR #6084](https://github.com/isogeny-labs/crypto/pull/6084), commit
63eae45c7f211ffd5de9607f3f8784da5af8098e, preceded every scientific mode. All
35 changed study blobs matched remote Git, and all 32 frozen source/input/runtime
hashes passed before and after the run and replay. Parent and independent static
review preceded the final warning-free O3 build. The initial two compiler
indentation warnings and the source-review corrections remain documented.

| Corrupted copy | Native rejection |
|---|---|
| y coordinate | signed generic reference mismatch |
| operation count | dispatch counter formula |
| false check | false/nonboolean check |
| removed point | exact array scope required |
| omitted mandatory check, compared with itself | exact key roster required |
| omitted source hash, compared with itself | exact key roster required |
| duplicated point, compared with itself | duplicate toy input |
| missing signed reference ledger, compared with itself | exact key roster required |

The comparator requires exact root/check/source/input/nested rosters, unique
identities, signed references and counter formulas before comparing all semantic
fields. Only five named timing/RSS observations are excluded. Fresh replay uses
the same arithmetic sources; direct toy Vélu uses a different map algorithm over
shared field primitives. This is not independent arithmetic replication.

Evidence: [toy](publication/toy.json), [P-192](publication/p192.json),
[carrier](publication/carrier.json), [original archive](publication/local-20261130-a.tar.gz),
[qualification archive](publication/qualification.tar.gz),
[hash manifest](publication/RESULT_INPUTS.sha256), [source custody](publication/source-custody.json),
[run instructions](RUN.md), and [draft typed assessment](assessment.json).
The prior endpoint record1656Z remains invalid and record1716Z remains its
separate qualified supplement; neither is rewritten by this study.

## Requirement status and next obligation

The fixed dispatch, full toy/P-192 controls, actual carrier coordinate square,
fresh replay and eight corruption tests are complete at the stated scope.
Exact call accounting is complete at its declared boundaries; field/group
internals and kernel discovery are explicitly unpriced. Equivalent CPU-cost
benefit, a cheap same-curve action, quotient-walk behavior and full-order scalar
extraction remain open. A concrete next evaluator experiment is to adapt the
existing base-polynomial jet evaluator to signed extension y while preserving
these full guards and the generic fallback, then compare its exact cost ledger.
