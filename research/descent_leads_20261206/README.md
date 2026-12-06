# Descent leads for the p31 frontier: the descent is probe-throughput-bound

Date: 2026-12-06. Owner focus: CM and cover/decompositions of E(F_p); this note
is the generic-curve follow-up after the C20 correction (PR #6990), which
retracted the negation-image relation trick as a bookkeeping artefact. CM
special curves (j = 0, j = 1728) are out of scope by owner instruction.

## 1. Grounding (measured constants, benchmark curve)

Benchmark: y^2 = x^3 - 3x + 21 over p = 2^31 - 1, n = 2147487637, B = 1536,
K = B(B+1)/2 = 1,180,416 pair keys, T = 1024 targets.

| quantity | value | source |
|---|---|---|
| pair-graph build | 29.4 ms (fic, hash) to 40.6 ms (anchor64) = 25-34 ns/pair | measured, `prime31_bitmap_20261123/artifacts/probe_*.json` |
| probe, 2 MB prefilter | miss 1.87 ns, hit 1.15 ns, FPR 6.78% | same |
| probe, hash only | miss 4.24 ns | same |
| descent | 67.1 ms / (1024 x 909 steps) = 73 ns per walk step | measured, anchor64 / corpus harness |
| hit probability | 2K/n = 0.0011 per step (5533 relations / 5.04M trials) | measured |
| charged frontier | setup 44.1 + descent 67.1 = 111.2 ms | measured |

Cost model [pcc:unverified]:

    T_total = c_b K + c_p T n / (2K),   c_b ~ 34 ns/pair, c_p ~ 73 ns/probe.

At B = 1536 this gives 40 + 69 = 109 ms, matching the measured 108-111 ms
[pcc:unverified]. The amortised optimum is K* = sqrt(c_p T n / c_b), and at
that optimum T_total = 2 sqrt(c_b c_p T n) = Theta(sqrt(T n)).

Two consequences:

1. The per-solve cost is already at the generic sqrt(n) scale once the
   precomputation is amortised over T targets; no constant-factor change
   escapes that [pcc:unverified].
2. Every constant-factor cut in c_p or c_b cuts the frontier by the square
   root of the factor after re-optimising B, so a 4-6x probe cut is worth
   about 2-2.4x end to end and a 2x build cut another 1.4x [pcc:unverified].

This is why the B sweep (LEADS O) and the disjoint-band lead (LEADS M) could
not move the frontier: they change the hit *count* per trial, not the cost per
probe, and at density one the hit count is not the bottleneck.

## 2. Lead Q1: probe-throughput descent (offset expansion)

Decouple the probe from the walk step. For each walk point
cur = a g + b q, probe x(cur + c g) for several offsets c, not only c = 0.
A hit means

    b q = +/-(P_i + P_j) - (a + c) g,
    d   = [s (u_i + u_j) - (a + c)] b^{-1} mod n,

with u_i = log_g(P_i) the precomputed logs. The implication was checked on 200
random cases with 0 violations (`scripts/lead_check.sage`) [pcc:unverified].

Each extra probe costs one mixed addition (about 16 multiplications) plus the
membership test, about 20-25 ns, against 73 ns for a full walk step, so the
probe count per unit work rises by k [pcc:unverified]. This is the m = 3
decomposition with the third summand restricted to a small offset set; it is a
throughput gain, not a hit-probability gain.

Prediction: descent 67 -> 20-25 ms at k = 8-16, frontier 111 -> about 65 ms
[pcc:unverified].

Falsification: instrument the descent with k in {1, 2, 4, 8, 16}; plot charged
ms and trials/target. Expect a monotone decrease toward about 22 ms.

## 3. Lead Q2: x-only differential-addition walk

Drop the y-coordinate and the per-step inversion. With x_g = x(g),

    x_{k+1} = [2 (x_k + x_g)(x_k x_g + a) + 4b] / (x_g - x_k)^2 - x_{k-1},

checked on 200 random pairs on the benchmark curve, 200/200 correct
(`scripts/lead_check.sage`) [pcc:unverified]. Batch-normalise (X:Z) per block
to form the probe key. The sign is no longer tracked; resolve it with the
existing final verification (try d and -d, accept the one with
scalar_mul(d, g) = q), which costs one scalar multiplication per hit, not per
probe [pcc:unverified].

Prediction: walk step 73 -> 15-20 ns; with Q1 the probe cost falls to about
12-15 ns and the descent to about 12-15 ms [pcc:unverified].

## 4. Lead Q3: difference (Kummer) keys

x(P_i - P_j) shares the denominator (x_j - x_i)^2 with x(P_i + P_j), and

    x(P+Q) x(P-Q) = [(x_P x_Q - a)^2 - 4b (x_P + x_Q)] / (x_Q - x_P)^2,

checked on the same 200 pairs, 200/200 correct [pcc:unverified]. The second
key therefore costs about 3 extra multiplications plus one insert per pair, not
a second addition chain. K doubles (1.18M -> 2.36M), so the probes per target
halve (909 -> 455) for about +50% build [pcc:unverified].

Prediction at fixed B: descent 67 -> about 34 ms, build 40.6 -> about 60 ms,
net -15%; the real gain appears after re-optimising B (Q5) [pcc:unverified].

## 5. Lead Q4: sorted-array pair graph

Replace the FxMap inserts (about 15-20 ns of the 34 ns/pair build) with a
sequential push into a Vec plus a radix sort, and probe with the existing 2 MB
prefilter (6.78% false-positive rate) plus binary search, so only about 7% of
probes touch the array [pcc:unverified].

Prediction: build 40.6 -> 20-25 ms [pcc:unverified]. Falsification: build ms
and probe ns behind a `--membership sorted` flag.

## 6. Lead Q5: re-optimise B after Q1-Q4

With c_p cut 4-6x and c_b cut 1.5-2x, the amortised optimum
K* = sqrt(c_p T n / c_b) drops by about 1.7-2.4x, i.e. B from 1536 to about
1000-1300, and T_total = 2 sqrt(c_b c_p T n) drops as the square root of both
cuts [pcc:unverified].

Prediction: frontier 111 -> about 35-50 ms (2.2-3x) [pcc:unverified]. The B
sweep must be re-run on the changed binary; the old local minimum at 1536 is a
consequence of c_p/c_b, not a constant.

## 7. Artifact check (the C20 lesson)

Q1 and Q3 add genuinely new decompositions with known coefficients, not images
of existing rows, and the descent is a search rather than a matrix trick. Q2
changes arithmetic only and resolves the sign exactly by verification. Judge
all five by charged wall-clock and trials/target, never by rank or row counts
[pcc:unverified].

## 8. Status

Q1-Q5 are constant-factor levers on the measured frontier, not exponent
changes. A genuine 2^{o(b)} would need a sublinear descent (n/K -> n^{1-eps})
or a subquadratic pair-graph build (K -> n^{1/2-eps}), which is the A1 door and
remains open. Next step: run the Q1 falsification on the anchor64 binary.

## 10. Q3 measurement: difference keys double K and the hit rate, but the build is now the larger half

Standalone measurement at p = 2^31 - 1 with the anchor64 factor base
(64 anchors x 24 strides, |F| = 1536 points; scripts `q3_keys.py`,
`q3_build.py`) [pcc:unverified]:

| key set | distinct keys K | pairs | overlap |
|---|---|---|---|
| sums x(P_i+P_j), i<=j | 1,163,590 | 1,180,416 | - |
| differences x(P_i-P_j), i<j | 1,162,113 | 1,178,880 | 2,712 with the sums (0.23%) |
| union | 2,322,991 | | |

Hit rate on 100,061 valid random points: 0.000979 with sums only versus
0.001979 with the differences included (2.02x), against the Poisson reference
2K/n = 0.001084 and 0.002163 (measured/predicted ~0.90 in both arms, a
factor-base structure bias that cancels) [pcc:unverified].

So the mechanism is confirmed: K doubles, probes per target halve (923 -> 462),
and the descent halves [pcc:unverified].

Cost verdict: at fixed B the build doubles while the descent halves, which is
a net loss with the current constants (build ~25-27 ms versus descent ~17 ms,
c_p ~ 17.6 ns/probe). Re-optimising B downward makes it roughly neutral: the
model total scales as sqrt(r/2), where r is the marginal build cost of the
second key per pair, so r = 1.5 gives about -11%, r = 2 is a wash and r = 2.5
about +12% [pcc:unverified]. The Python build ratio is not usable because the
per-pair pow inversion dominates there, while anchor64 uses a batched inversion
and the marginal cost is 2 multiplications plus one FxMap insert.

Verdict: Q3 is mechanism-confirmed but end-to-end bounded to about +/-15%, and
its sign depends on the unmeasured Rust insert cost r; it is not the 2x that
the hit-rate doubling suggests. Since the build is now the larger half of the
frontier, Q4 (sorted-array build) is the better target: it cuts the build
without changing K, so it does not move the optimum [pcc:unverified].

## 11. Q4/Q5 measured: the sorted-array build is not resolvable, the prefilter is the only stable win

Standalone benchmark (`scripts/q4_bench.rs`, built from the committed anchor64
primitives; 64 anchors x 24 strides, 1,180,416 pairs, host shared and noisy)
[pcc:unverified]. Probe mix is realistic: 0.1% hits, the rest random misses.
Each structure is built twice (hash, sorted, hash, sorted) as an order control.

| quantity | median | range (5 runs) |
|---|---|---|
| hash build | 46.1 ms | 31.7-58.8 (second build 34.2-58.2) |
| sorted build (arithmetic + radix sort) | 25.2 ms | 21.3-61.9 (second build 37.5-48.9) |
| hash probe | 3.93 ns | 3.48-6.52 |
| hash probe with 2 MB prefilter | **2.20 ns** | 2.15-4.17 |
| sorted probe (binary search) | 52.8 ns | 32.2-81.7 |
| sorted probe with prefilter | 5.58 ns | 4.90-18.13 |

The double-build control shows the host noise is larger than the effect: the
second hash build ranges 34-58 ms and the second sorted build 37-49 ms, so the
apparent 45% build saving is not resolvable [pcc:unverified].

Verdict: Q4 is **not supported**. The sorted build is not measurably cheaper
under the noise, and the sorted probe path is measurably worse (+3.4 ns per
probe at the median, about +3.2 ms over 1024 x 930 probes). The only stable
signal in the table is that the 2 MB prefilter halves the hash probe cost
(3.93 -> 2.20 ns, about -1.6 ms end to end), and that is already implemented
as `Membership::Prefilter`; it is a configuration choice, not new code
[pcc:unverified].

Q5 closes analytically with the measured constants. With `c_b = 25 ns/pair`,
`c_p = 17.6 ns/probe`, T = 1024 and n = 2,147,487,637, the model
`T(B) = 12.5 B^2 + c_p T n / B^2` (ns) has its optimum at B = 1577 and
T = 44 ms, against the current B = 1536 and the measured 44-46 ms. The current
base size is within 3% of the model optimum, so there is nothing to re-optimise
[pcc:unverified].

Queue status: Q1 closed (-20% descent), Q2 closed with low headroom, Q3 closed
(mechanism confirmed, end-to-end bounded to about +/-15%), Q4 closed negative,
Q5 closed (no action). The descent/build optimisation line is exhausted on this
host; the only stable remaining lever is the prefilter membership flag, and the
larger frontier delta is the in-flight r222-r260 revision, which is uncommitted
work outside this PR.

## 12. Q3 end to end: difference keys win about 20% at B = 1056

The Q3 cost question left open in section 10 (the marginal cost r of the second,
difference key) is settled here by measurement, first isolated, then in the real
frontier harness.

**Isolated insert cost** (`scripts/q3_insert.rs`, 5 rounds, minima): FxMap
insert 3.31-3.45 ns/op at 1.18M entries, 4.15-4.27 ns at 2.36M, Vec push
0.34-0.51 ns.  So the second key costs about 4.2 ns of insert plus 2 ns of
field arithmetic, r = 1.18-1.25 against a 25-34 ns/pair build [pcc:unverified].

**In situ build** (the same chunked batch-inversion build, hash map only, both
build orders): sums-only 19.7-20.0 ms versus sums + differences 28.8-29.6 ms,
so r = 1.44-1.49, higher than the isolated estimate because the second key is
interleaved with the arithmetic [pcc:unverified].

**End to end** (the frontier harness with a `--diff-keys` flag: payload
`(i<<12)|j|0x800`, `pair_diff_y` for the sign, `u_i - u_j` in the descent log
and `-s t_j` in the anchor coefficients).  Every run below passes the harness's
log gate: 1024/1024 targets, 0 mismatches, 1536/1536 base logs
[pcc:unverified].

At fixed B = 1536 (5 paired rounds, medians): pair graph 22.4 -> 40.9 ms,
descent 15.8 -> 9.0 ms (trials/target 930.5 -> 473.0), charged total
43.2 -> 52.6 ms.  So at the base's optimum the difference keys lose, exactly
as the cost model says: the build nearly doubles, r = 1.83 in the real
harness [pcc:unverified].

Re-optimising B changes the answer.  B sweep (3 rounds per cell, medians of
charged ms):

| B | base | differences |
|---|---|---|
| 768 | 65.0 | 39.3 |
| 1152 | 41.9 | 34.4 |
| 1536 | 39.8 | 45.9 |
| 1920 | 50.1 | 67.1 |

The difference variant's optimum is lower, and a finer sweep puts it at
B = 1056 (44 anchors x 24 strides): 31.7 ms, versus 32.4 at 960, 35.1 at 1152,
40.6 at 864 and 37.9 at 1248 [pcc:unverified].

Seed robustness, base 1536 versus differences at 1056 (2 rounds each):
39.1/31.4 (0.803), 39.8/31.1 (0.782), 39.9/31.0 (0.776), 38.1/32.7 (0.859);
median ratio about 0.79 [pcc:unverified].

Configuration check at B = 1056: hash membership 31.4 ms, prefilter 33.2,
bitmap 70.8; split 44/24 31.4, 33/32 31.6, 66/16 33.8, 48/22 33.7.  The 2 MB
prefilter is a loss end to end (it adds about 2 ms of build and the descent is
walk-bound, not lookup-bound), which retires the "prefilter is the stable win"
reading of section 11 [pcc:unverified].

**Verdict.** Difference keys are a real constant-factor win of about 20% end to
end, but only at the variant's own optimum B ~ 1056; at the base optimum they
lose 22%.  That is consistent with the model ratio sqrt(r/2) and with the
descent halving exactly as predicted.  It is not an exponent change
[pcc:unverified].

**Erratum.** Sections 2 and 3 write the minimised total as
`T = 2 sqrt(c_b c_p T n)`; the correct minimised total is
`sqrt(2 c_b c_p T n)`.  The ratio between configurations is unaffected, and the
quoted 44 ms follows the correct formula [pcc:unverified].

## 13. Scale-up: a payload-width bug, and the Q3 win holds at p = 2^32

The earlier scale note (section 12, caveat ii) reported that at p ~ 2^32 the
relation stage needed 127.8M trials for full rank and that the descent hung at
2^34.  That was not a fundamental limit: the difference-key payload packed the
second pair index in 11 bits (`(i << 12) | j`, with `j & 0x7ff` on decode).
With |F| = 2072 points (259 anchors x 8 strides) the indices 2048-2071 wrap, so
both the sum and the difference rows were corrupted, which inflated the rank
tail and made the descent accept unverifiable hits [pcc:unverified].

Fix: pack `(i << 14) | (j << 1) | df`, i.e. 13 bits for `j` (up to 8191) and a
flag bit in position 0, decoded identically in the relation and descent probe
paths.  After the fix, at p = 4,294,967,291 (n = 4,294,959,973) with 259x8
(2072 points, 260 unknowns):

  relation stage trials  713,728 (base) versus 403,456 (differences), so the
      doubled hit rate now halves the relation work as well;
  charged total, 1024 targets (medians of 2 rounds): base at B = 2072
      88 ms (pair graph 45, relations 20, descent 21, 951 probes/target);
      differences at B = 1368 (171x8) 67 ms (pair graph 27, relations 15,
      descent 23, 1102 probes/target); differences at B = 1464 70 ms.

So the difference-key win is about 24% at p = 2^32 (67 versus 88 ms), at or
slightly above the 20% measured at p = 2^31, and the difference variant's
optimum shifts down to B ~ 1368 at this scale.  The previously reported
relation-stage blocker was the wrapped payload, not the rank-tail cost
[pcc:unverified].

Caveats: one seed and two rounds per cell (host noise of a few ms); targets
1024; the harness revision (r222-r284) is still uncommitted, so this section
describes a patch rather than a committed change.

## 14. Scale sweep with the fixed payload: the win persists to 2^34

Same harness and fixed payload, 1024 targets, two rounds per cell, medians
[pcc:unverified].

| p | base, best B | differences, best B | ratio |
|---|---|---|---|
| 2^31 (benchmark) | 39.4 ms at B = 1536 | 31.4 ms at B = 1056 | 0.80 |
| 2^32 (4,294,967,291) | 88 ms at B = 2072 | 67 ms at B = 1368 | 0.76 |
| 2^33 (8,589,934,583) | 148 ms at B = 2928 | 123 ms at B = 2072 | 0.83 |
| 2^34 (17,179,869,143) | 303 ms at B = 4144 | 262 ms at B = 2928 | 0.87 |

At 2^33 the difference sweep was 2072/123 ms, 2344/138, 2584/160, 2928/216,
and the base 2928/148.  At 2^34 the base was 303 ms at B = 4144 (pair graph
215, relations 59, descent 24, 1001 probes/target) and the differences were
262 ms at B = 2928 (pair graph 166, relations 68, descent 25, 1019
probes/target), 307 ms at 3464 and 589 ms at 4144 [pcc:unverified].

So the lever holds across four scales, about 13-24%, shrinking slowly as the
pair-graph build becomes the dominant term and the difference optimum sits at
a smaller B.  At 2^34 the doubled table at B = 4144 hits a memory cliff (pair
graph 535 ms), which is why the optimum stays at 2928.

Caveats: two rounds and one seed per cell (a few ms to tens of ms of host
noise, larger at 2^34); targets 1024; the harness revision is still
uncommitted, so this remains a described patch.
