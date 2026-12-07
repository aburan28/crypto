# Matched compact endpoint panel passes full replay

[pcc:unverified] Actual result for `20261130T1539Z-conductor80-compact-endpoints-resume-v6-f-l0`:32 synthetic targets, six measured rounds plus warmup, three arms/methods and seven scalars with64 actual calls per batch. Prime kernel parameter80 bits, field161 bits, ECDLP subgroup32 bits. Global compact geometry/End-conductor certification and conventional80-bit compact-domain Weierstrass coefficients remain open.

Native6,762rows/2,240paired core checks pass. Independent GP:1,372recoveries,4,704scalar-batch outputs,686IC calls,6,179endpoint checks and1,601compact root/norm/projection checks. Rust confirms301,056scalar calls and100,352compact scalar lifts including warmup.

| Arm | Method | Recovered/attempted | Cold median ms | Cold Q1–Q3 ms | Core median ms |
| --- | --- | --- | --- | --- | --- |
| Original E | rho | 192/192 | 228.063 | 159.891–309.841 | 226.438 |
| Original E | BSGS | 192/192 | 395.606 | 330.789–430.639 | 394.714 |
| Original E | bounded signed-two-sum IC | 0/192 | 1552.245 | 1523.422–1596.538 | 1550.557 |
| Compact C via Pi | rho | 192/192 | 241.172 | 163.363–324.194 | 215.579 |
| Compact C via Pi | BSGS | 192/192 | 407.982 | 353.286–457.991 | 384.933 |
| Compact C via Pi | bounded signed-two-sum IC | 0/192 | 1569.505 | 1538.069–1615.307 | 1544.437 |
| E projected-generator control | rho | 192/192 | 213.936 | 140.768–292.859 | 212.890 |
| E projected-generator control | BSGS | 192/192 | 382.597 | 324.483–433.137 | 381.090 |
| E projected-generator control | bounded signed-two-sum IC | 0/192 | 1556.014 | 1525.952–1593.664 | 1554.811 |

These are descriptive L0 observations, n=192 per arm/method. Quartiles use Rust linear interpolation at(n−1)p; no confidence interval or independent-sample assumption. No admitted speed ratio or causal conductor effect. Actual IC B32/cap10,000 failures are retained. All core arithmetic is PrimeMont4 on E; compact map/context/membership/recovery costs are charged separately. The projected-generator control receives identical points/seeds and has exact non-clock core outputs/counters.

Each compact scalar repetition performs a canonical lift. Scalar results are explicitly64-call batches, sharing class/input setup within that batch. BigUint/group/field counters overlap and are unpriced. Legacy result.wall_ns is solver-core time; endpoint_costs.cold_total_wall_ns is whole cold time. Teardown/serialization/input-file read/fixture generation/external replay are excluded.

The original1,800s trial is preserved whole as resource-censored6,342rows. The successor validates/copies5,796complete-round rows and preserves546partial-round rows, then repeats the whole final round. Separate-process provenance is explicit; no one-process total is invented. Restart qualification matches all6,762non-clock rows/counters/order and both replay vectors on a separate p43/B8 control, with1,932prefix rows byte-identical,50,170GP checks and all five prefix-negative rejections. Actual data remains B32. Prior compiler/interface/invalid-toy-base failures remain archived.

See the [three-page PDF](report.pdf), [solver graph](solver-diagnostics.svg), [scalar graph](scalar-diagnostics.svg), [Rust-recorded statistics](analysis.json) and [additive actual evidence](../../research/prime_conductor_gap80_20261031/rust-compact-endpoints-20261130/endpoint80-compact-evidence.json). Canonical IC/timing leaderboards and the conventional conductor graph remain unchanged; the largest conventional crossing with completed endpoints remains44 bits. Further actual80-parameter fields and high-fidelity wall admission are open.

Whole completed raw361,872B SHA`d24262660225f26378ce68bf04b0c5b4741d30600647f4925bdf6b8b5a0fc40c`; Rust analysis7,932B SHA`16688e0661dbf077987563a9b59308ece881bc2226a5c3984227545a3a4dd0de`. Internal manifests/extraction/exact repacks pass. Owner-authorized whole Git custody; no localS3upload/full-CI claim. Sources: frozen v3/v6 code, exact f13 backend and previous Miller/Kummer/duality/ordinary-order references linked in predecessor README. KB unavailable as recorded; no world-record/novelty/formal-proof claim.
