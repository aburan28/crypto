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
remains open. The Q1 falsification has been run on anchor64 (section 9): it
closes at -20% descent, not 3x, and redirects the remaining work to Q3/Q4
(build-side).

## 9. Q1 falsification on anchor64 (measured 2026-12-06)

The offsets patch was applied to a local copy of the in-flight frontier revision
(anchor64.rs with the r222-r260 walk optimisations, which is uncommitted work in
the main checkout and is not included in this PR) and built with
`rustc --edition 2021 -O`. Benchmark: anchors 64, strides 24, targets 1024,
seed 20261123, membership hash, 5 runs per k [pcc:unverified].

| k offsets | probes/target | descent median ms | charged median ms |
|---|---|---|---|
| 1 (baseline) | 930.5 | 21.0 | 54.3 |
| 2 | 931.0 | 18.5 | 51.3 |
| 4 | 932.0 | 17.3 | 51.7 |
| 8 | 934.1 | **16.8** | 51.6 |
| 16 | 937.7 | 16.9 | 50.4 |

All runs: 1024/1024 targets solved, 0 failures, 0 restarts. The k = 1 arm
reproduces the unpatched binary exactly on the deterministic metric
(930.5 probes/target), so the harness is unchanged by the patch
[pcc:unverified].

Verdict: Q1 gives **-20% descent (21.0 -> 16.8 ms) and about -5% end to end**,
not the predicted 3x [pcc:unverified]. The prediction assumed the corpus.rs
Jacobian walk at 73 ns/step; the frontier's r78 affine walk already costs about
22 ns per probe (21 ms / 1024 / 930), so an offset probe costs almost exactly
one walk step and there is no throughput multiplier to collect. The measured
gain is only the amortisation of the per-iteration bookkeeping (live list,
snapshot, write-back) over k probes, and it saturates at k = 8
[pcc:unverified].

Consequences: Q1 closes as a minor constant-factor win; Q2 (x-only walk) has
little headroom left for the same reason (the step is already about 20 ns, so
its predicted 73 -> 15-20 ns saving is mostly already banked by r78/r222). The
remaining measurable levers are build-side: Q3 (difference keys, doubles the
hit rate) and Q4 (sorted-array build). Q5's re-optimisation should use the
measured c_p ~ 22 ns, not 73 ns, which moves the predicted optimum toward
smaller B and makes the build cost relatively more important [pcc:unverified].

Caveat: the host is shared and noisy; the charged totals span 47.5-55.0 ms
across all arms, so only the descent medians (spread about 1 ms within an arm)
are resolved. The deterministic probe counts are the reliable signal
[pcc:unverified].
