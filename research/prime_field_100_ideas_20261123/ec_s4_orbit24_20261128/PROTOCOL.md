# Frozen S4 permutation/sign quotient, full same-target pipeline

Frozen 2026-11-28 before either measurement. `[pcc:unverified]` This is a
new #24 relation-generator comparison, separate from the prior 7,876 versus
469 pair-specialization panel. The algebraic basis is the symmetry of
Semaev's [summation polynomial](https://eprint.iacr.org/2004/031.pdf)
and commutativity of EC addition. Both arms solve the same single public
target with a 16-point base and exact modular rank admission; a third arm
is the same-target Floyd rho already specified in both sources.

## Fixed workload and exact quotient proof

Use `E/F_1031:y²=x³+x+17`, prime order 1061, a curve selected by the
unrelated frozen #29 first-eligible rule before this S4 experiment. Let G
be the first liftable point with `x≥100`, using GP's deterministic root;
guard its order 1061. The factor base is the first 16 nonzero liftable x
values ascending, ending at 30. The target is the next such point
`Q=(32,sqrt(32³+32+17))`; only coordinates are supplied to collection.
This curve has no previous #24 S4 relation outcome. All points have prime
order and target/base separation is guarded.

For each `R=aG+bQ`, build the same exact `S4(X,Y,W,x(R))` resultant.
The original baseline tests every ordered triple `(i,j,k)∈[1,16]^3`
and eight sign masks, admitting only exact signed sums equal to R.
The quotient tests `i≤j≤k` (there are `C(18,3)=816` multisets) and only
masks 0..3. For a tested signed sum U, admit its row if U=R; if U=−R,
admit the complementary mask `7−m` because global sign reversal sends U
to R. `R` is nonzero of odd prime order, so R≠−R. For each multiset,
`S4=0` iff at least one tested half-mask gives U=R or U=−R; both arms
guard this against exact point arithmetic. Every full ordered witness maps
under slot permutation to an unordered witness with the same coefficient
row, and global sign reversal covers the four omitted masks. Conversely,
every quotient row is an actual full-grid row. Thus the *set of distinct
rows*, its span and every per-target rank gain are preserved, even though
raw ordered witness multiplicities differ. This proof includes repeated
indices because slot permutation still preserves the coefficient row.

Phase 0 scans `a=1..64,b=0` until base rank16; phase 1 scans
`a=0..64,b=1` until rank17. Each newly independent row is printed with
`[a,b,i,j,k,mask]`, and any full-rank solution is checked against all base
points and Q. The same frozen Floyd rho starts from G+Q with coefficients
(1,1), uses x mod3 buckets, 10,000-iteration cap, and verifies any log.
If either S4 arm censors, preserve it and compare exact ranks/caps; no
new target or scan schedule. Max 129 R points. Baseline max 528,384 S4
triple evaluations and 4,227,072 signed patterns; quotient max 105,264
triple evaluations and 421,056 signed patterns. Target/resultant/rank/solve
work is charged, along with complete cold curve/base setup. Baseline and
quotient run as separate cold GP processes in that fixed order; each runs
its own same-target rho. CPU/wall milliseconds and counted work are
reported, but single sequential timings are not an isolated speed ratio.

No random streams. Rho's deterministic initial state and transition are
identical across arms. The independent qualifier will replay all accepted
rows with fresh point arithmetic and S4 zeros, solve the systems, and
check both logs; it will not claim to re-evaluate every rejected triple.
Stop on GP stderr, missing sentinel, nonzero shell exit, identity/rank
mismatch, or curve/target mismatch. Preserve failures and do not silently
change inputs. No cloud or external target.

The prelaunch `scripts/checkpoint.sh gate` exited `2` for missing
`.resume/RESUME.md`; no S3 checkpoint was made. The user's explicit prior
local-only bypass admits this bounded public run; the gate did not pass.
GP 2.17.3. Frozen source SHA-256:

- [Ordered baseline](BASELINE.gp): `b24e777d880bc9334858a50e1fd906837f777ab02963e09c43a6781b60e0da06`
- [Permutation/sign quotient](QUOTIENT.gp): `2d90dff08b831e959f22537c8a2f8eb566361ba4264888ddec1049d967eec7fe`

Run each once from worktree root, in this order:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/BASELINE.gp > research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/BASELINE.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/BASELINE.stderr.txt
gp -q < research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/QUOTIENT.gp > research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/QUOTIENT.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/QUOTIENT.stderr.txt
```

Capture each shell exit immediately in its corresponding `.exit.txt`.
No result is admitted at this freeze point.

## Independent replay freeze, after both producer receipts

Both producers exited `0`, had empty stderr and completed; the baseline
and quotient accepted-row lists are visibly identical, and both solved
the same fixed Q. This is not yet an independent admission. The frozen
[qualifier](QUALIFIER.gp) SHA-256
`1db58769118d621d41cd39f6411c6a0c6f91bb5ac222189edc0b3e59b6072c64`
parses both accepted-row lists, checks every row by fresh point addition
and S4 resultant, independently solves each 17-column system, and verifies
every base point and Q. It then derives all base scalars by subgroup
multiplication and compares the *complete distinct relation-row sets*
from all ordered 8-mask triples and all unordered 4-mask triples on each
of the nine exact R points, by modular scalar congruence. This full-set
check is independent of the producers' point-sum enumeration; it does not
re-evaluate S4 on every rejected triple. Inputs are the frozen producer
stdout SHA-256 `93bbdf25426cced0d2b9398b11c8b17b06429fe5dbfd3a482e562c119f9627d9`
and quotient stdout SHA-256
`16d2ac48a3e0edbf952996e60492dfe8907be6c6749c3ecf58200d85021eff66`.
One invocation:

```sh
gp -q < research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/QUALIFIER.gp > research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/QUALIFIER.stdout.txt 2> research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/QUALIFIER.stderr.txt
```

Capture exit in `QUALIFIER.exit.txt`; require empty stderr, exact sentinels,
matching full sets and all point checks. Same local-only checkpoint bypass.
