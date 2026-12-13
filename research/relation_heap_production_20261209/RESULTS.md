# Qualified production heap result

Actual result: all20production and14frozen unit tests pass;432complete three-path
proof replays and3024exact diagnostic negative refusals pass. All36legacy cases,
108legacy pairs and216new native pairs pass, including1116legacy and1836new
mutation assertions,6legacy and8new unsupported refusals. Separate frozen-Tree
arithmetic replays36/108/216full proofs and rejects2/5/5sabotage views. Every614
legacy output file and648new original/proof/basis file is literal-byte identical
to the frozen archive. Source/input/worker postchecks pass. [pcc:unverified]

All256fresh full-production objects were emitted. Normal Cargo archive assembly
fails ENOMEM101under the original address limit. The qualified alternate route
uses complete compiler metadata, all256object thin archive and GNU BFD lazy final
linking within the original limits. Three native compile exits and all six
native/auditor runtime exits are0. This passes correctness through that explicit
route; it does not pass ordinary Cargo, an optimized build or a whole-root suite.

The initial auditor compile fails E0618because a local string shadows the basis
decoder. The exact first source and diagnostics are retained; renaming the local
binding fixes compilation without arithmetic/acceptance changes. The pre-call
freeze refuses before any native call while this worker is missing. Two shell/
sparse setup refusals are retained. Read-only guards and all historical failures
remain available; no failed attempt is silently counted as a pass.
