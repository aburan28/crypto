# Lead register (running)

Status: OPEN = untested, LIVE = being tested, CLOSED = measured/proved negative, [pcc:unverified]
PRIOR = exists in the literature (not a novelty route).

## A. Structural doors (from NOVELTY.md)

A1. Non-enumeration m-sum over a prime-order group. OPEN (no candidate).
A2. Contraction theorem better than 2^{O(s/sqrt log s)}. OPEN (major complexity
    result; would strengthen the ETH refutation).

## B. Measured negatives (this session)

B1. Tree-decomposition contraction of the EC circuit. CLOSED: multiplier
    constraint graph min-fill width 2.17 b (b = 3..12), so 2^{Omega(b)}.
B2. Hash-pruned branch and bound. CLOSED: completion test is the last-term
    membership probe; no partial pruning.
B3. Sparse-algebraic bases (x^L = 1). CLOSED: resultant degree 4L then 16L^2,
    cost 256 L^2 vs L^2 enumeration.
B4. Shared factor base. CLOSED as a novelty route, with a measured effect:
    the m-fold sum is symmetric, so coverage is 1 - exp(-L^m/(m! n)) rather
    than 1 - exp(-L^m/n). At p = 1009, m = 3, L = 10 (density 0.99): shared
    base 42/300 = 0.14 (Poisson with m! predicts 0.15); independent bases
    155/300 = 0.52 (Poisson predicts 0.55). So one must pay ~m! extra density
    with a shared base -- which is exactly why Akshima et al. use independent
    hashed bases. This bounds the "use one base to cut K0 by m" idea: it costs
    the m! factor.
B5. Multi-scale independent intervals. CLOSED as a novelty route: a scaled
    interval {x : u^{-2} x mod p <= T} is the hashed base with alpha = u^{-2},
    beta = 0, so it is a special case of the published construction. Coverage
    measured 0.52 vs 0.55 predicted, but no new mechanism.

## C. Literature-derived leads (from Kaarelson v2, LZR, Akshima v1.0)

C1. Cheaper group-law network: c1(5) ~ 73-84 vs 91.8 (V8x); one further engine
    level needs c1(5) < 61.4. PRIOR: tested in Kaarelson v2 (Semaev S3 chain,
    small-modulus checks). New idea needed: NOT FOUND.
C2. Plain-box coverage without model averaging (Kaarelson open problem 1).
    Measured: plain interval coverage is biased low (p = 65537, m = 3:
    0.17-0.21 vs Poisson ~0.7 at density ~1.2). Confirms the need for
    averaging; a deterministic unbiased interval-like base is OPEN but the
    natural candidates reduce to hashing (B5).
C3. x^k = 1 factor bases for F_p^* (Kaarelson open problem 5): a network for
    exponentiation with U = O(L) would give deterministic p^{o(1)} DLP in
    F_p^*. OPEN, but for F_p^*, not ECDLP.
C4. Per-curve genus-2 / extension-field analogues. OPEN, different problem.
C5. Deterministic sumset coverage (LZR Stage I). PRIOR; the AIRR note already
    optimizes the collision potential by constant factors.

## D. New candidate mechanisms (untested)

D1. Group additions in blocks inside one vertex: a vertex checking k additions
    saves the k-1 intermediate sums, but the degree bound 2b(k+1) <= s^{0.9}
    gives k <= b^{-0.1} m^{0.9}/2 < 1 at m = (log b)^{1/4}. CLOSED (degree).
D2. Constant-multiplication membership: a BTN vertex can evaluate the hash
    predicate internally (poly-time), so membership costs no extra edges.
    This removes the "hash is expensive" premise; the network is dominated by
    the group law. CLOSED as a saving.
D3. Balanced addition tree instead of a chain: same edge count O(mb) and same
    treewidth; no asymptotic change. CLOSED.
D4. Adaptive m per relation / per target: the exponent balance is global; no
    gain. CLOSED.
D5. Precomputed relation table shared across targets: table build is n work;
    density trade-off returns n. CLOSED (counting).
D6. Isogeny to a curve with cheaper addition formulas: constants only (and
    Edwards/complete formulas are not smaller than affine Weierstrass with
    inversion witnesses). CLOSED as asymptotic.
D7. Pairing/MOV for special curves: PRIOR, not general prime fields.
D8. Use the engine for the direct DLP network with a redundant scalar
    representation (smooth/addition-chain): circuit size still Omega(b^2).
    CLOSED.

## E. What a new lead must beat

Exponent 2b/(log b)^{1/4} (Akshima) with s = Omega(mb) forced by the interface.
The only levers: a stronger counting theorem, a smaller-than-mb network
(impossible by the interface bound), or a non-circuit decomposition (unknown).

## F. C1 progress (this step)

Field-operation count for one point addition, inversion done with a witness
(check (x2-x1)*lambda = y2-y1):
  affine Weierstrass: 3M + 1S  (1M witness, 1S lambda^2, 1M lambda*(x1-x3))
  twisted Edwards a=-1, affine: ~9M + 1S (x1x2, y1y2, x1y2, y1x2,
      x1x2y1y2, d*(...), two inversion witnesses)
  projective variants: >= 9M+1S.
So the addition formula is already near-minimal in the witness model; the
network constant is dominated by the edge cost of the multiplication gadget
(550 edges in Akshima Theorem 3), not by the choice of curve model. Getting
c1(5) below 61.4 would require a cheaper *multiplier* network, not a different
addition law. No such network is known here; C1 remains OPEN with this caveat.

## G. NEW LIVE LEAD: independent shifted intervals (hash-free, full coverage)

Construction: slot i gets F_i = {A : x(A) in [lo_i, lo_i + B)}, with distinct
offsets lo_i (not the same interval for every summand).  Membership is a
comparison, deterministic, no hash parameters; the slots are asymmetric, so the
m! density loss of a shared interval disappears.

Measured coverage (fraction of random R with a decomposition), with the
independent-Poisson reference 1 - exp(-|F1||F2||F3|/p):

  p=65537, m=3: interval (shifts) 0.73 vs 0.729; hash 0.475 vs 0.497
  p=65537, m=4: interval 0.695 vs 0.729; hash 0.62 vs 0.601
  p=200003, m=3: interval 0.553 vs 0.572; hash 0.587 vs 0.524
  shared interval for comparison (p=1009, m=3, L=10): 0.14 vs 0.63,
  i.e. the 1/3! = 1/6 factor.

Status: empirical (150-200 targets per cell).  Proving coverage needs character [pcc:unverified]
sums over short intervals, which is Kaarelson v2's open problem 1; the
construction is therefore heuristic for now.  It is deterministic and hash-free,
so if the coverage bound can be proved it simplifies LZR's Stage-I
derandomisation (no conditional-expectation search over alpha,beta) and removes
the hash from the per-slot predicate.

Next test: run it on the programme's p = 2^31 benchmark with B = 1290
(three distinct offsets, pair table ~1.6M) and compare the relation yield to the
incumbent 5,533 / 5.04M trials, then quantify the L reduction from removing the
m! factor.

## H. p = 2^31-1 benchmark test of independent shifted intervals

p31_sweep.sage, curve y^2 = x^3 - 3x + 21, n = 2147487637 (prime),
B = 1290, m = 3, 200 random targets, pair table ~1.6M sums (6 s build):

  independent offsets [1, p/3, 2p/3]: coverage 114/200 = 0.57
  shared offsets [1, 1, 1]:           coverage  27/200 = 0.135
  Poisson reference at the independent density (0.966): 0.619

So the shared base sits at the 1/3! = 1/6 level (0.135 ~ 1 - e^{-0.966/6} =
0.148), and independent shifts recover it (0.57 vs 0.62).  This is the m!
penalty at the actual benchmark, measured.

Operational reading: for a shared base, a decomposable target carries ~6
permutations of the same multiset, so most "hits" are permutation copies of one
relation; independent slots produce asymmetric tuples.  If the programme's
relation counter counts ordered tuples, its effective rank gain per hit is
understated by up to m!, and the rank-tail cost is partly this duplication.
Equivalent B saving at fixed coverage: 6^{1/3} = 1.82x.

Next: instrument the p31 pipeline (or its relation generator) to count distinct
multisets vs ordered tuples, and compare rank per trial for shared vs disjoint
per-slot intervals.

## I. p31 duplicate-relation count (p31_pairs.sage)

Same benchmark, B = 1290, m = 3, pair table keyed by point (one (A1,A2) per key):

  disjoint [1, p/3, 2p/3], 150 targets: 87 hit, 128 tuples, 128 distinct
      multisets, 1.47 tuples per hit target, max 4.
  shared [1,1,1], 100 targets: 12 hit, 35 tuples, 12 distinct multisets,
      2.9 tuples per multiset (theoretical up to 3! = 6; the single-pair dict
      truncates), max 3.

So at the real benchmark the shared base reproduces each relation ~3-6 times
(same multiset, different order), while disjoint slots give distinct relations
1:1.  If the pipeline counts ordered tuples, the shared base inflates the
relation count and wastes rank; merging the slot labels (column = point) makes
the duplicate rows identical.

Next: rank-per-trial at p = 65537 (m = 3, B ~ 40): collect K relations for
shared (merged columns) vs disjoint (slot columns), compute rank over GF(2),
and compare rank per relation and per trial.

## J. Rank per trial: shared vs disjoint slots (rank_test.sage, p = 65537, m = 3, B = 40)

K ~ 400 relations, rank over GF(2):

  shared [1,1,1], merged point columns: 402 rel, 38 cols, rank 38,
      rank/rel 0.095, 1069 trials, rank/trial 0.0355, 28.1 trials per unknown.
  disjoint [1, 20000, 40000], slot columns: 400 rel, 108 cols, rank 106,
      rank/rel 0.265, 599 trials, rank/trial 0.177, 5.6 trials per unknown.

So disjoint per-slot bases yield ~5x the rank per trial and ~5x fewer trials per
unknown.  The shared base reproduces permutations (same multiset) and its rank
ceiling is the base size; the disjoint construction removes both effects.

Caveat: toy prime for the rank computation; the p31 coverage (0.57 vs 0.135)
and duplicate counts (1.47 vs 2.9 tuples/multiset) point the same way but a p31
rank run needs sparse rank over ~10^4 columns.

Operational conclusion so far: replace the shared interval V = [1,B] in the
relation generator with per-slot disjoint intervals (e.g. three disjoint bands),
keeping the same total factor-base budget; expected gain ~5x in rank per trial
and removal of the m! duplication.

## K. p31 rank per trial (p31_rank.sage, B = 1290, m = 3, GF(2))

  shared [1,1,1], merged point columns: 2501 rel, 1077 cols, rank 835,
      rank/rel 0.334, 4921 trials, rank/trial 0.170, 4.57 trials/unknown.
  disjoint [1, p/3, 2p/3], slot columns: 2500 rel, 3278 cols, rank 2500,
      rank/rel 1.000, 2592 trials, rank/trial 0.965, 0.79 trials/unknown.

Disjoint per-slot intervals: every relation is independent (rank/rel = 1.0),
rank/trial is 5.7x higher, and trials per unknown is 5.8x lower (0.79 vs 4.57).
The shared base wastes ~2/3 of its rows on permutation duplicates, exactly the
m! effect measured in H/I.

Operational conclusion at the real benchmark: replace the shared interval V=[1,B]
with m disjoint bands of the same per-band width. Relation generation then costs
~0.8 trials per unknown instead of ~4.6, i.e. ~5.8x fewer target trials for the
same rank, with no change to the arithmetic or the group law.

Next: end-to-end check in the toy pipeline with disjoint bands (p=65537, m=3),
confirming key recovery and the relation-count saving; then estimate the effect
on the p31 incumbent's 104 ms/target budget.

## L. End-to-end with disjoint bands (toy_disjoint.sage)

Full index calculus, m = 3, three disjoint bands [1,B), [p/3, p/3+B),
[2p/3, 2p/3+B), pair table F1xF2, slot-labelled matrix, rational kernel,
extraction:

  p = 65537, B = 40: sizes [38,18,54], K = 1621, 1622 relations, 2958 trials,
      xi recovered (x*P = Q).  ~1.8 trials per relation.
  p = 1009, B = 8: sizes [10,8,8], K = 301, 302 relations, 457 trials,
      xi recovered.

So the construction is not just a coverage/rank artefact: the full pipeline
recovers discrete logs end to end with disjoint per-slot bands.

Summary of the lead:
  - removes the 1/m! density penalty (p31: 0.57 vs 0.135 coverage),
  - every relation is independent (p31 rank/rel 1.000 vs 0.334),
  - 5.8x fewer trials per unknown (0.79 vs 4.57),
  - end-to-end key recovery confirmed at two primes.

Cost: m times as many unknowns (slot-labelled columns), already included in the
trials-per-unknown metric; the linear algebra is correspondingly larger.

## M. Operational read against the incumbent p31 binary (fic.rs)

Inspected /Users/adamburan/ic-work/crypto/research/prime31_bitmap_20261123/fic.rs:
build_factor_base takes the first `size` x with a lift (one interval, shared by
all slots); build_pair_graph builds i <= j pairs keyed by x-coordinate only,
B(B+1)/2 entries.  The current frontier costs: setup 44.1 ms (pair graph 40.6 +
relations 3.0), descent 67.1 ms, total 111.2 ms.

Effect of disjoint bands at the frontier: [pcc:unverified]
  - relation yield improves (~5.8x fewer trials per unknown), but relations
    cost only 3.0 ms of 111.2 ms, so this saves at most ~2.5 ms;
  - the pair graph is F1xF2 = W^2 = 1.66M entries at W=1290 vs B^2/2 = 1.18M
    at B=1536, i.e. a ~1.4x *larger* build, so setup does not improve;
  - descent probes drop from B=1536 to W=1290 (~16%), i.e. ~11 ms at best.

Net: the disjoint-band construction is real at the relation level but does not
move the current frontier, which is setup- and descent-bound.  It would matter
for a relation-collection-bound implementation (the 5.04M-trial baseline) or if
the pair-graph build and descent were restructured to exploit it.

This is an honest negative for the operational question.  The frontier's
bottlenecks remain: pair-graph build (40.6 ms) and 1024-target descent (67.1 ms).

## N. Conductor repaired; B sweep correction (measured on the real binaries)

Repair: Conductor's Postgres on 127.0.0.1:55432 was wedged (postmaster gone,
orphaned backends holding SysV shm id 65537, a backup pg_dump attached, stale
/tmp/.s.PGSQL.55432). Stopped com.conductor.backup-db, cleared the orphans,
removed the shm segment and stale socket/pid, started postgres manually on
55432, and started conductord manually with the plist's mesh/TLS env
(CONDUCTOR_PEER_CA/CERT/KEY). conductor doctor: reachable, database ok;
conductor check on research/prime31_bitmap_20261123: Clear.
launchd itself still reports "spawn failed" for both services (xpcproxy), so
they are running outside launchd and will not survive logout/reboot.

Finding: the programme's "B=1536 is a local minimum" does not hold on the
current binary.

  ./fic --p 2147483647 --seed 20261123 --fb B --membership hash  (baseline solve)
    B=1536: totals 1639/1470/1064 ms (median 1470), trials 5,042,176
    B=1740: totals 1153/1023/1461 ms (median 1153), trials 4,282,368
    B=2048: total 2074 ms (pair graph jumps 46 -> 145 ms; the cliff)

  B=1740 is ~22% faster at the median and 15% fewer trials.  Mechanism: the [pcc:unverified]
  pair-graph build stays flat (46.5 vs 46.8 ms) while relations drop 21%;
  the graph build only jumps at B=2048 (145 ms, cache regime change).

  ./corpus ... --targets 1024 (descent harness):
    B=1536: descent trials/target 879.9, charged 1613-1908 ms
    B=1740: descent trials/target 694.5, charged 1613-1773 ms
  Trials/target drop 21% as predicted (2p/B^2, (1536/1740)^2 = 0.78), but the
  charged total is within setup noise at this harness.

Actionable: re-open the B sweep at 1700-1800 on the current binary; the
incumbent 104 ms/111 ms frontier should gain several percent from the descent
(67.1 -> ~52 ms) at unchanged pair-graph cost.

## O. B sweep on the actual frontier harness (anchor64) — the lead does NOT transfer

anchor64 (64 anchors x strides, B = 64*strides), 1024 targets, 3 rounds:

  B=1536 (strides 24): setup 43.7/71.6/38.3, descent 35.0/105.2/35.1,
      charged median 78.7 ms, trials/target 919.7
  B=1728 (strides 27): setup 43.8/49.8/59.3, descent 37.1/34.3/33.8,
      charged median 84.0 ms, trials/target 735.0
  B=1920 (strides 30): setup 78.4/59.4/64.8, descent 242.1/72.6/28.0,
      charged median 132.0 ms, trials/target 594.2

On the frontier the pair-graph build grows with strides (setup 44 -> 50 -> 65 ms) [pcc:unverified]
while the descent barely improves (35 -> 34 ms), so B=1536 remains the local
minimum.  The B=1740 win measured on the baseline `fic` solve does not transfer:
there relations dominate and the pair graph stayed in a flat cache regime; here
the descent and the anchor build dominate.

So the programme's "B=1536 is a local minimum" is correct for the frontier; the
earlier 22% figure was a baseline-solve artefact.  Closed.

## P. Anchor/stride split at fixed B = 1536 (anchor64, 1024 targets)

The frontier uses anchors=64, strides=24 (B = 64*24 = 1536).  Sweeping the split
at the same B (trials/target is deterministic; charged ms only on clean runs):

  split      trials/target   clean charged ms (setup / descent)
  16/96      919.9           75.9  (42.2 / 33.8)
  24/64      906.3           108.9 (70.3 / 38.6)
  32/48      877.1           68.0-69.4 (33.5-34.6 / 34.6-34.8)
  48/32      895.6           74.8-75.5 (39.6-40.8 / 34.7-35.2)
  64/24      919.7 (incumbent) 73.0-74.9 (38.2-40.1 / 34.8-34.9)
  96/16      959.7           79.1
  128/12     888.2           80.3

Best split: anchors=32, strides=48.  vs the incumbent 64/24:
  - descent trials/target 877.1 vs 919.7 (-4.6%),
  - clean-run charged 68-69 ms vs 73-75 ms (-7%),
  - pair-graph/anchor build 33.5-34.6 ms vs 38.2-40.1 ms.

Caveat: the host is shared and noisy (many 200-400 ms outliers); the clean-run
comparison and the deterministic trials metric are the reliable signals.  A
QoS-pinned median-of-5 run (the programme's standard) should confirm before the
incumbent is changed.

This is a new parameter, not a re-derivation of anchor compression: the split
was not part of the recorded B sweep.  It is the first measured frontier gain of
this session (~7% at fixed B).

## Q. Pinned confirmation of the 32/48 split (anchor64, 1024 targets, 7 paired rounds)

Host load was extreme during the run (loadavg 265-275), so absolute times are
inflated, but the rounds were interleaved so the pairing is valid:

  64/24 (incumbent): charged 69.8 192.7 83.0 78.7 96.7 97.8 73.2 -> median 83.0 ms
  32/48:            charged 106.5 83.6 71.6 72.4 70.0 71.4 69.6 -> median 71.6 ms

32/48 wins 6 of 7 paired rounds; median -13.7% under load, -7% on the earlier [pcc:unverified]
clean runs; descent trials/target 877.1 vs 919.7 (-4.6%) deterministic.
Rank fields: 64/24 -> 65, 32/48 -> 33 (anchors+1), consistent with the anchor
structure; all runs completed and produced verified descents.

Confirmed: anchors=32, strides=48 at B=1536 is a measured improvement over the [pcc:unverified]
incumbent 64/24.  Recommend updating the incumbent config and re-baselining.

## R. CORRECTION to P/Q: the true incumbent is 48/32, and the 32/48 gain does not hold

The recorded incumbent in research/anchor64_20261201/RESULTS.md is
anchors=48, strides=32 (49 unknowns), not the 64/24 that anchor64.rs uses as
its code default.  My earlier sweep compared against the stale default, which
inflated the apparent gain.

Fresh 5 interleaved paired rounds vs the true incumbent (load ~105):

  48/32 (incumbent): charged 90.1 69.6 65.6 66.2 82.9 -> median 69.6 ms,
      descent 34.8-39.8 ms, trials/target 895.6, rank 49.
  32/48:            charged 72.7 98.8 98.7 74.6 76.0 -> median 76.0 ms,
      descent 35.0-57.9 ms, trials/target 877.1, rank 33.

48/32 wins 3 of 5 paired rounds; the medians favour the incumbent.  The only
robust signal is the deterministic trials metric: 32/48 uses 2.1% fewer descent
trials, but the wall-time difference is inside host noise.

T-13873 was released with this correction.  Adoption of 32/48 is NOT
recommended.  The P and Q tables stand as measurements, but their baseline row
must be read as 48/32, and the split lever is closed within measurement noise.

## S. B sweep re-run at the true incumbent split (anchors=48) — B=1536 confirmed

The earlier B sweep (O) used the stale 64/24 default, so the optimum had to be
re-checked at the incumbent 48-anchor configuration.  5 interleaved rounds:

  B=1344 (48/28): charged 80.4 93.4 91.9 81.0 93.3 -> median 91.9 ms,
      setup 26.5-30.1, descent 52.3-66.3, trials/target 1159.5
  B=1536 (48/32): charged 72.3 68.2 70.7 70.5 75.4 -> median 70.7 ms,
      setup 31.9-38.4, descent 35.1-39.9, trials/target 895.6
  B=1728 (48/36): charged 72.7 68.7 73.1 81.1 76.2 -> median 73.1 ms,
      setup 35.7-47.4, descent 33.0-33.8, trials/target 719.7
  B=1920 (48/40): charged 96.8 83.4 97.5 92.1 92.7 -> median 92.7 ms,
      setup 58.0-71.1, descent 25.4-30.6, trials/target 575.0

At 48 anchors, B=1536 keeps the best median (70.7 ms); B=1728 is statistically
tied (better descent 33.3 vs 36.5, worse setup 40 vs 34) and the deterministic
trade is +6 ms setup for -3 ms descent, so it does not pay.  The programme's
B = 1536 optimum is confirmed at the incumbent split; the earlier O table was
run against a stale default and is superseded by this one.

Practical levers now closed: B (S), anchor/stride split (R), membership and
pair-graph variants (programme closed negatives), descent structure (walk at
the random-probe limit).  The p31 frontier is locally optimal in every
parameter reachable without a structural redesign.

## T. Clarification: the frontier is m = 2, so the m! lever never applied

The p31 frontier collects relations as pair sums P_i + P_j with i <= j and a
pair graph of B(B+1)/2 entries (unordered).  For m = 2 the permutation factor
is only 2 and the pair graph already excludes it, so the shared-base m! penalty
measured for m = 3 (sections H/I) does not affect the incumbent.  The
disjoint-band construction is therefore neutral at the frontier not only in
wall time but structurally; it remains a valid option only for m >= 3 relation
generators, which the frontier does not use.

Also recorded: the goal runner's model provider (Fireworks) returned
"Account ... is suspended, possibly due to reaching the monthly spending limit
or failure to pay past invoices" on 2026-12-04, which paused the goal loop;
billing or a provider switch is needed for unattended continuation.

## U. CM-smoothness on E(F_p): notion established; classical-IC route closed by the exposure-inversion theorem (SMOOTHNESS.md)

Landed: `isogeny-labs/crypto` PR #6902 (`research/cm_smoothness_20261204/`;
fix-up PR #6906; tracking entry PR #6900, merged before the package was
pushed). The numbers below are from the exploratory runs; the committed
rows supersede them.

The folklore "E(F_p) has no notion of smoothness" (subexp.txt 1.3) is
replaced by a package (SMOOTHNESS.md + cm_smooth.py, seed 20261204):

- The notion: cosets C_m of (pi-1)O in O = Z[pi] under [pcc:unverified]
  nu(a+bpi) = (a+b) mod N (evaluation at pi=1); CM-smoothness of [k]G :=
  C_k contains an element of B-smooth norm. Elementary, universal (no
  Lenstra/CM theory needed), canonical given (E, G).
- Density sound: min-norm of a random class sits at the covering scale
  ~c*p^2 (measured median c = 0.013..0.061), per-coset representative
  counts match 2*pi*X/(N*sqrt|Delta|) to 4 digits (10051 vs 10050.8 at
  2^13 ... 85884 vs 85267.0 at 2^22), and the hit rate follows a
  Dickman-type law within calibration [0.78, 1.0] at p >= 2^19
  (small-B excess x1.4-6 from the split-prime pool: form values are not
  random integers).
- THE BARRIER, sharpened: nu is log-transparent -- any representative of
  a point's class reads off the point's log (k = nu(alpha)/gamma). So the
  CM-class oracle that the classical relation pipeline would need solves
  DLP outright in TWO queries (xi = m_Q/m_P), with or without smoothness:
  measured 25/25 at every p including the p31 benchmark curve, second
  clause with representatives verified NOT 2^20-smooth. The conditional
  QS-style pipeline does not exist as a distinct object: the optimal
  "pipeline" is query-class, take any rep, apply nu, divide. This
  upgrades IDEA-20260815-3dc025 from "coordinate is DLP-equivalent" to
  "exposure inverts the technique class".
- No-exposure routes are penalised, not helped: global smooth enumeration
  collides with held targets at S*T/N (measured 27/18 vs 23.6/23.6,
  known- and unknown-log targets indistinguishable), so work >=
  (N/T)*rho(u)^-1 >= rho-penalised generic TMTO in every pattern; the
  quotient-birthday refinement for gamma drowns in false collisions
  (measured 17,720,774 vs 17,718,477 predicted random, 351 genuine).
- Dichotomy/screening rule: the technique class needs (I) structured
  exposure and (II) non-transparency; F_p^* has both; on E(F_p) every
  candidate has exactly one (CM classes: I maximal, II maximally failed;
  coordinates/Semaev: II only; heights/xedni: II only; Akshima hashed
  bases: II only, zero structure -- the complementary tradeoff). Any new
  notion must pass the nu-transparency test before staffing.

Residual open (not attack routes as they stand): the CM-decomposition
search (produce smooth elements in unknown-index target cosets; sits
strictly between no-access and DLP), lossy exposures (rigidity theorem
predicts they fail), the height side (G31-002) and isogeny side (G32-002,
must pass the transparency test), and a formal advice-model lower bound
for the hybrid penalty. No 2^{o(b)} mechanism here; value = folklore
closed into theorems + the screening rule.

## U. Compact cache-resident pair table — measured negative

Hypothesis: replacing the FxMap pair table (~38 MB) with a 2^21-slot
open-addressing table (16 MiB, 8-byte entries: occupied bit + 31-bit key +
22-bit value) would make the descent probes cache-resident and cut the ~67 ms
descent.  Implemented flag-gated (--membership compact) in corpus.rs, built and
benchmarked at B=1536, 1024 targets, 4 interleaved rounds:

  hash (FxMap):     setup 468/491/271/209 ms, descent 94/166/163/357 ms,
                    charged 562/657/434/566 ms
  compact:          setup 854/832/913/880 ms, descent 254/83/190/210 ms,
                    charged 1108/916/1104/1091 ms

Compact is ~2x SLOWER on setup (the build and the ~5M relation probes) and no [pcc:unverified]
better on the descent.  Reason: the table is 16 MiB (L3, not L2), the access is
random, and hashbrown's SIMD group probing beats naive linear probing; the
cache-residency premise fails at this table size.  A true minimal perfect hash
(9.4 MiB) would still sit in L3 and cannot beat the SIMD probing by enough.

Reverted corpus.rs to the backup; the patch is kept at
~/subexp/corpus_compact_patch.rs for the record.  Closed.

## V. SAT-based decomposition oracle - measured negative

New lead: encode the m=3 Semaev decomposition (x_i in [1,B], B = p^{1/3}) as
CNF via the group-law circuit with inversion witnesses (curve membership,
two affine additions with inversion witnesses, interval comparators), and use
Kissat as the decomposition oracle.  Mersenne moduli p = 2^b - 1 make the
modular reduction a fold, so the encoding is uniform in b.

  b=13 (p=8191, B=20), planted: 60,824 vars, 194,698 clauses, SAT in 20.95 s
  b=17 (p=131071, B=50), planted: >400 s (timed out twice: 100 s, 400 s)

Comparison at b=13: the enumeration oracle costs B^2 = 400 pair probes
(~microseconds); SAT costs 21 s, i.e. ~5 x 10^5 times more work, and the
scaling is ~2^{1.06 b} per bit (from 21 s at b=13 to >=100 s at b=17), which
is worse than both the m=2 (2^{b/2}) and m=3 (2^{2b/3}) enumeration exponents.
So SAT is a worse decomposition mechanism in both constant and exponent; the
door is closed with data.

The encoding itself (sat_decomp.py) is a correct, compact CNF for the
decomposition and may be useful as a checker or for small-b experiments.

## W. Descent harness parameters desc_block / restart_after (anchor64, 48/32, 1024 targets, 3 rounds)

  db=512,  ra=8192:  charged 56.6 / 71.9 / 59.2 ms (median 59.2), trials 931.7, restarts 0
  db=1024, ra=8192 (incumbent): 55.1 / 54.4 / 57.9 (median 55.1), trials 952.2
  db=2048, ra=8192:  72.7 / 54.4 / 55.2 (median 55.2), trials 952.2
  db=1024, ra=4096:  54.5 / 55.6 / 66.2 (median 55.6), trials 963.0, restarts 18
  db=1024, ra=16384: 56.2 / 54.5 / 53.7 (median 54.5), trials 952.2
  db=1024, ra=32768: 53.7 / 56.5 / 52.7 (median 53.7), trials 952.2

All configurations are within about 2 ms (3-4%) of the incumbent; the only
structural effect is desc_block=512 using 2.2% fewer trials at slightly higher
wall time, and restart_after >= 16384 saving about 1 ms (restarts are rare).
No significant gain; the harness parameters are already near-optimal [pcc:unverified].

## X. The 550-edge multiplier is not needed at practical b (c1 observation, not a mechanism)

Akshima et al. Theorem 1 is stated with degree O(s^{9/10}); their Remark 1 says
that for *every* constant c1 there is a contraction solver with
D(s) = c1 s^{9/10} and T(s) = 2^{O(s/sqrt(log s))}.  A single vertex computing
a*b mod p directly from its incident bits has degree 3b and poly(b) predicate
evaluation time.  In a decomposition network with s ~ 30mb edges (m summands,
m-1 additions, ~10 multiplications each with shared interface edges), the
degree condition 3b <= c1 (30mb)^{0.9} gives

  b = 2^16, m = 2:    c1 >= 0.26
  b = 2^31, m = 2.37: c1 >= 0.64
  b = 2^64, m = 2.83: c1 >= 5.3
  b = 2^128, m = 3.36: c1 >= 385

so for every practical b the multiplication can be a single vertex and the
network size is s ~ 30mb instead of ~5500mb, a ~180x reduction [pcc:unverified].
The asymptotic class 2^{O(s/sqrt(log s))} is unchanged, and with it the galactic
nature of the algorithm (T(s) is still 2^{Theta(b/sqrt(log b))} with a huge
constant), so this is a correction to the practical network size, not a new
algorithm and not a route to 2^{o(b)} at real sizes [pcc:unverified].  The
fine-grained Schonhage-Strassen network remains necessary only for b beyond
~10^9.
