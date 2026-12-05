# Prime31 paired query and factor-base development results

All results are development evidence [pcc:unverified]. The input is the public
Prime31 X34 curve and prime-order subgroup. Single-threaded release runs used
a shared host. The frozen protocol and seed manifest are in this directory.

## Four-sum query

The existing scan visits the full signed pair table. For entries at the same
abscissa, the affine slope denominators are equal. The candidate computes the
inverse once per run of equal denominators within each batch and uses each
entry's own ordinate for the complement and exact witness check. The
equal-abscissa exception follows the original group law. Lookup, collision
checks, setup and witness output were unchanged between the timed arms.

| B | Signed probes per query | Empty queries of 8 | Median paired scan/shared wall ratio |
|---:|---:|---:|---:|
| 128 | 32,512 | 7 | 1.209 |
| 256 | 130,560 | 3 | 1.153 |
| 512 | 523,264 | 0 | 1.184 |
| 1024 | 2,095,104 | 0 | 1.142 |
| 2048 | 8,384,512 | 0 | 1.097 |

All 40 pairs had identical ordered signed relation rows and identical lookup
and witness-check counters. The 15 direct-affine controls covered a pair-table
point, its negative and its double at each size. The five baseline A/A
replays matched counted work. For the first B2048 target, the denominator
updates went from 8,384,512 to 4,184,022. The log-log slopes against signed
table size were 1.0000 and 0.9997 for denominator updates and 1.087 and 1.106
for median wall. Signed probe counts remained equal and linear. This records
a reduction in arithmetic within the scan, with no evidence of a sublinear
query or a change to the pipeline exponent. The timing measures the
instrumented X34 scan and includes the candidate's control flow.

## Retuning

Ten fresh targets were paired across B values using the same coefficient
stream and stop rule. All 50 cells and the B677 A/A repeat recovered their
planted scalar and checked the public target in X34. The A/A counted fields
matched. Group work below includes pair setup, residual generation, probes
and verification. The wall intervals also include factor base construction,
table indexing and dense rank. The raw ring counters expose why the smallest
addition count need not give the shortest solve.

| B | Mean counted group work | Median paired B677/arm group work | Median cold wall (ms) | Median rank multiplications |
|---:|---:|---:|---:|---:|
| 677 | 11,625,464 | 1.000 | 685.8 | 10,264,003 |
| 900 | 9,709,697 | 1.226 | 658.2 | 23,623,659 |
| 1050 | 9,032,216 | 1.350 | 716.2 | 33,069,362 |
| 1200 | 9,496,332 | 1.272 | 783.4 | 49,801,661 |
| 1500 | 13,491,225 | 0.882 | 1752.6 | 345,827,062 |

B1050 reduced mean counted group work by 22.3% and took three or four
queries. B1200 took two or three. B900 had the lowest median wall on this
shared host, a 4.0% difference from B677. Native graph-pipeline retuning
remains unmeasured. X34 uses its standalone arithmetic and dense elimination.

## Matched tuned rho

The historical, hash-checked Prime31 auxiliary adapter built from
`d88d650950802bc4335f828151006fcae47909ec` ran exact RhoV3 v5 and v6
negation policies. Both recovered every target, and an independently coded
Python affine multiplier verified all 20 outputs and the two A/A outputs.
Each target used its own frozen walk seed, shared between rho policies.
The current-main adapter build rejected a changed dependency hash before
execution. The historical closure compiled with its pins intact.

| Policy | Median group additions and doublings | Range | Median matched X34 B677/rho group-work ratio |
|---|---:|---:|---:|
| RhoV3 v5 negation | 49,104 | 8,115–65,296 | 243.1 |
| RhoV3 v6 negation | 42,922.5 | 26,417–71,849 | 269.0 |

At 0, 0.1 and 1 GAE per counted dense rank multiplication or inversion,
the median paired X34/rho v6 ratios were 269.0, 292.6 and 504.5 for B677
and 231.1, 325.1 and 1,099.2 for B1050. These are sensitivity calculations
over the measured counters. Factor-base field work and lookup costs are
visible in wall or raw counters and have no price in these figures. The rho
driver ran both policies in one process per target and reports policy elapsed
time. There is no paired interleaved process-wall comparison between X34 and
rho and no independently admitted pipeline timing.

## Replay

- Build the X34 runner with `cargo build --locked --release` in this
  directory. Use `replay_paired.py --x34 <binary> <fresh-output-directory>`.
- Check out the pinned rho closure in a separate worktree. Copy the complete
  `rho/` driver directory into this same relative location in that worktree,
  and build it with `cargo build --locked --release --manifest-path
  <pinned-worktree>/<this-directory>/rho/Cargo.toml`. Use
  `replay_paired.py --rho <binary> <output-directory>` on the existing
  X34 output. The wrapper passes the rho seed and the public point coordinates.
- Extract `paired-evidence/raw.tar.gz` into a fresh directory and run
  `python3 check_paired.py <directory>` to verify the retained rows and
  regenerate `paired-evidence/summary.txt`. The archive includes CLI
  arguments, process exits, stdout and stderr, toolchain and binary hashes,
  and both rho build logs.

The ordinary Prime31 exact-query problem remains open. The candidate measured
here shares denominator arithmetic and retains every lookup, including queries
that return no relation. No PCC claim or leaderboard entry was created.
