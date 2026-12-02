# Frozen rank-reward online EC relation planner, item 29

Frozen 2026-11-28 before producer execution. The earlier [#29 policy](../EC_PLANNER_029_PROTOCOL.md)
used exact hit-count reward on a held-out F1019 curve and lost to a free static
block control in row rank. This distinct bounded policy uses **new-rank reward**
and a different disjoint held-out curve. It is a finite-state bandit over
exact EC relation candidates, not deep reinforcement learning, a sieve
interval implementation, or a complete target solver. `[pcc:unverified]`

Training is the same public `E/F_1009:y²=x³+x+14`, order 1013, deterministic
16-point factor base and next eight target points as the earlier control.
The new held-out rule is frozen without seeing outcomes: fix `p=1031`, scan
`b=1..30` ascending for the first prime-order
`E/F_p:y²=x³+x+b`, then select its first 16 liftable nonzero x points as
base and next eight as targets, using GP's deterministic square root. No
held-out target or relation label is used in training. Guard curve orders,
point membership/order, and exact signed candidate identities.

Per target, enumerate ordered triples of 16 base points and eight signs,
partitioned by first index into four blocks of 8192 candidates. Each
candidate requires two EC additions and a target comparison. Training
evaluates all four blocks on all eight training targets, charging 262,144
candidate patterns. For each block, accumulate its 24-column signed
relation rows across training targets and compute modular row rank; initialize
`q_b=rank_b/8`. Choose highest q (ties to lower block), evaluate only that
block on each held-out target, observe the **incremental rank** gained by
those exact rows relative to previous selected rows, then update
`q_b←(q_b+rank_gain)/2`. No unselected held-out label enters the policy.

Controls on the identical held-out target sequence and equal one-block
per-target budget: fixed training-best rank block (pays the same training
labels), static block 1 (no training), and upper-bit LCG selection with
state seed `20261125`, recurrence
`s←(1103515245s+12345) mod 2^31`, block
`1+((s div 65536) mod4)` (no training). The candidate budget is 65,536
patterns per held-out arm; rank computations and all training labels are
charged. Report exact hits, target coverage, rank gains, final modular rank,
CPU/wall, and full cold candidate charges. Four arms share a serial GP
process, so wall times are diagnostic. The target points are public; no
unknown-log recovery is attempted, so a rho comparison is inapplicable.

No external target or cloud. No stochastic stream except the fully specified
LCG sample; no retuning based on held-out outcomes. GP 2.17.3, one producer
invocation. Stop on parser/guard errors, missing sentinel, or nonempty stderr;
preserve failure receipts. An independent scalar-congruence replay of all
selected candidate blocks and rank outputs is required before a result is
admitted. The user's explicit prior local checkpoint bypass permits this
bounded public run when the S3 gate is unavailable.

Producer [source](PRODUCER.gp) SHA-256
`a85cfbd25a85da05084c00c326ff33c93d6cbbca78e9c14cc43222063d06e3fe`.
The prelaunch `scripts/checkpoint.sh gate` exited `2`: missing
`.resume/RESUME.md`; no S3 checkpoint was made. Invoke once from worktree
root:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_planner29_rank_20261128/PRODUCER.gp > research/prime_field_100_ideas_20261123/ec_planner29_rank_20261128/PRODUCER.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_planner29_rank_20261128/PRODUCER.stderr.txt
```

Write shell exit immediately to `PRODUCER.exit.txt`. This is a local-only
bypass, not a passed checkpoint gate.

## Scalar replay freeze after producer

The producer exited `0`, had empty stderr and the completion sentinel.
Its frozen curve scan selected `p=1031,b=17,#E=1061`; adaptive rank reward
chose block 4 on every held-out target. The independently written
[qualifier](QUALIFIER.gp) anchors public points by a fresh generator scan,
derives every base/target scalar by subgroup multiplication, replays exact
signed candidate congruences, training block ranks, all four selected
streams, per-target rank gains, and final ranks. It does not call the
producer's signed-point-sum function or use unselected held-out labels to
choose adaptive blocks. Source SHA-256
`bf01c90698b712843a87169512e404bcd470663a7d71c6a30b77e749d291169e`.
One invocation:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_planner29_rank_20261128/QUALIFIER.gp > research/prime_field_100_ideas_20261123/ec_planner29_rank_20261128/QUALIFIER.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_planner29_rank_20261128/QUALIFIER.stderr.txt
```

Capture exit in `QUALIFIER.exit.txt`; require empty stderr, exact ranks,
choices and sentinel. Same local-only checkpoint bypass.
