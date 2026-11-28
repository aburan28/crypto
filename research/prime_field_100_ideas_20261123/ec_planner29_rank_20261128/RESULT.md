# Item 29: rank-reward online planner on a disjoint EC curve

`[pcc:unverified]` Local public-curve relation-collection result. The frozen
[protocol](PROTOCOL.md), [producer](PRODUCER.gp), [producer raw](PRODUCER.stdout.txt),
[independent scalar qualifier](QUALIFIER.gp), and [qualifier raw](QUALIFIER.stdout.txt)
are in this directory. Both invocations exited `0`, had empty stderr, and
printed completion sentinels. The prior #29 hit-reward policy used a different
held-out curve; this run changes the reward to new modular relation rank and
uses a predeclared first-eligible prime-order curve at `p=1031`.

The deterministic scan selected `E/F_1031:y²=x³+x+17`, prime order 1061.
Training on the disjoint F1009 curve yielded block hit totals
`[37,37,51,49]` and 24-column ranks `[15,15,17,18]`; rank-based q values
therefore favored block 4. On the eight held-out targets at x
`[32,36,37,40,42,43,44,46]`, the online updates did not change the
selected block: every choice was 4. The rank-reward policy and fixed
training-best control were therefore identical in candidate stream and
outcome on this panel.

| Held-out arm | Block choices | Exact hits | Targets covered | Final row rank / 24 | Cold candidate patterns |
|---|---|---:|---:|---:|---:|
| Online rank-reward | `[4,4,4,4,4,4,4,4]` | 75 | 8/8 | 23 | 327,680 |
| Fixed training-best rank | `[4,4,4,4,4,4,4,4]` | 75 | 8/8 | 23 | 327,680 |
| Static block 1 | `[1,1,1,1,1,1,1,1]` | 55 | 8/8 | 23 | 65,536 |
| Fixed-seed upper-bit LCG | `[1,1,3,1,4,1,1,1]` | 61 | 8/8 | 22 | 65,536 |

Every held-out arm evaluated exactly 65,536 signed candidate patterns,
131,072 point additions, and 65,536 target comparisons. The two trained
arms also paid 262,144 training patterns, 524,288 additions, and 262,144
comparisons. Producer CPU/wall milliseconds were training `384/456`, online
`108/166`, fixed training-best `106/114`, static `97/158`, random `98/120`;
the arms ran serially in one process, so these wall readings are diagnostic.
Training plus online CPU was 492 ms against static's 97 ms in this run,
before any cross-process timing uncertainty. More exact hits did not add a
rank dimension beyond the free static control. The policy did not exhibit
an online choice change during the eight held-out targets, so this panel
does not demonstrate a feedback benefit.

The separately written qualifier anchored all 24 points on each curve to
verified generators and recomputed the exact signed-hit labels, training
block ranks, all selected streams, per-target rank gains and final ranks
using scalar congruences rather than the producer's point-add collector.
It reproduced the online rank-gain vector `[6,2,3,2,2,5,2,1]` and all
four arm totals. The fixed public targets have no unknown-log solve in this
protocol; a same-target rho comparison is not applicable. This is a finite
state bandit control, not the original deep-RL sieve-interval algorithm.
An EC sieve interval definition, cheap reward signal and a cold rank/target
advantage over static selection remain required.

SHA-256: producer source
`a85cfbd25a85da05084c00c326ff33c93d6cbbca78e9c14cc43222063d06e3fe`,
producer stdout `066c35c5718d65cc86888be3878f8cce05696e6e95e9704accda9122e6fe0d16`,
qualifier source `bf01c90698b712843a87169512e404bcd470663a7d71c6a30b77e749d291169e`,
qualifier stdout `68a87694ab9d2f495ac0c2d0468032bcdaf63acb15c2e20676d9f08d250fd09d`.
The checkpoint gate exited `2` for missing `.resume/RESUME.md`; the
user-authorized local-only bypass applied. No S3 checkpoint is claimed.
