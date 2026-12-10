# Existing P-224 sign controls:32more terms replayed

All32opposite-sign reconstruction/check pairs completed with normal zero
exits, matching every old expected cover term. No native case failed,
timed out or was omitted. Together with the168original-model cases in
PR7500, the native replay now covers all200recorded cover terms. This is
unsigned producer verification with two code modules, not a signed independent
arithmetic verdict or new point-count/sampling study.

| P-224 stream candidate | Original model sum | Opposite-b sum |
|---|---:|---:|
|777 omitted|144|162|
|1485 omitted|120|156|
|5736 omitted|162|108|
|7026 published|82|104|

The absolute score changes on isomorphic elliptic models. The fixed cover
family is defined using chosen coordinates/branch points, so its score is
not an intrinsic numeric invariant of the elliptic isomorphism class.
The classification is nevertheless robust to every choice between these
recorded two signs: the largest published score104is below the smallest
omitted score108. This is exactly the old sensitivity claim, now checked
from equations, not a new fitted rule or independent prediction.

The prime satisfies p=1mod4, so E_b and E_-b are isomorphic by
(x,y)->(-x,i*y), i²=-1. The d1cover degrees match across each sign pair:
12,24,18,6in candidate order. The explicit pair maps for that symmetric
branch choice explain this as a consistency control, not a historical test.

This does not identify an original acceptance rule or caller, recover an
omitted historicalG, or establish a cryptographic weakness. A representation-
specific acceptance hypothesis would have to specify the historically used
coefficient/root convention before its predictions. No new root variant,
metric, cutoff, curve or label was selected after inspecting this replay.
The separate22/126endpoint-conditioned table audit remains a finite-family
calibration, not a causal probability; these sign checks do not silently
extend or recalibrate that search family.

Raw evidence is replay001/, frozen inputs CASES.tsv and
ORIGINAL-SIGN-OBSERVATIONS.json. Source/binary bindings and compile receipts
are retained. The new Rust launcher refuses overwriting results and stops
on any failure. Its first syntax build and next warnings-as-errors failure
are retained in build001/build002; corrected build003and two tests pass.
No native worker ran under either failed launcher build.

No original coefficient/score/claim/keyring/receipt was rewritten. The
negative decimal coefficient passed to the worker is exactly the declared
opposite residue, and packet binding checks the literal input. No frozen
Python, random generation, scalar search, new point count, paid job,
scientific upload, credential or infrastructure change occurred. PR7500's
pending resolver was not raced; new source/evidence are initially local
pending safe lane integration.
