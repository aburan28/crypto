# One-root and target-aware Semaev root search

## Requirement and status

| Requirement | Status | Evidence |
| --- | --- | --- |
| Return one exact root without all-root enumeration | Implemented and verified `[pcc:unverified]` | `one-root`; 900 randomized certificates across nine field/curve fixtures |
| Find whether a root is in an x-coordinate target set | Implemented and verified `[pcc:unverified]` | `target-root`; 900 randomized hit and 900 randomized miss certificates |
| Avoid coefficient materialization | Source-inspected implementation property `[pcc:unverified]` | Both paths consume lifted input points directly and never call `poly_from_roots` |
| Characterize hit/miss and target-size crossover | Provisional measurement complete | Two retained benchmark series; final serial integration benchmark remains open |

## Semantics

For input points `P_1,...,P_(m-1)`, `P_1` is fixed positive. A mask bit selects
the sign of each subsequent point. Therefore

```text
S = P_1 + sum_i epsilon_i P_i
```

certifies one root `x(S)` whenever `S` is finite. If `S` is the identity, the
certificate is the projective root at infinity and the specialized affine
polynomial has a degree drop. Returning infinity preserves exact semantics.

When only one root is needed, selecting a mask and computing `S` takes `m-2`
point additions, versus producing `d=2^(m-2)` signed sums. This is an algorithmic
change in requested output, not a faster all-roots implementation `[pcc:unverified]`.

## Target-set algorithm

For a target x-coordinate `q_x`, lift one `Q=(q_x,q_y)`. A root matches the
target exactly when some fixed-sign decomposition satisfies

```text
L + R = Q  or  L + R = -Q.
```

Split the sign variables into a left and right group. Enumerate both groups in
Gray order, hash full right-hand curve points, and query `Q-L` and `-Q-L` for
each target and left sum. A matched hash entry reconstructs the complete sign
mask; recomputing that signed sum is the returned certificate.

The split is chosen by minimizing the simple work model

```text
2^right_bits + 2 * target_count * 2^left_bits.
```

All `Q-L` additions for a given target/sign use one batch inversion. The first
prototype used one affine inversion per probe; its slower results are retained
as unsuccessful evidence rather than overwritten.

## Correctness evidence

`make test` exercises all three campaign fields and all three curve models. The
target extension adds:

- 900 randomly selected sign masks checked against the complete signed-sum root
  multiset;
- 900 target hits recovered with a recomputable sign-mask certificate; and
- 900 curve-point target misses checked against complete enumeration.
- nine explicit edge fixtures covering a projective infinity root beside a finite
  root and a repeated finite root.

The benchmark performs an additional per-case untimed equality check against
complete MITM enumeration before timing. It validates the hit/miss classification
and every returned mask.

## Production global-negation quotient

The maintained Rust path in `src/cryptanalysis/prime_summation_roots.rs` adds a
quotient that was not present in the imported C++ target search. For a nonempty
right half, complementing every right sign sends `R` to `-R`. The target search
therefore fixes one right sign positive, stores one canonical representative of
`{R,-R}`, and retains the representative's orientation. A lookup either reuses
the stored right mask or complements every right-mask bit before replay.

Consequently, `2^right_bits` nominal signed sums require exactly
`2^(right_bits-1)` enumerated right representatives when `right_bits > 0`.
Split selection prices that stored count, and the CLI reports both
`right_signed_states` and `right_stored_states`. Release-mode cross-checks replay
every distinct target root in the seven-point fixture, include an infinity
right-sum control, and retain exact hit/miss behavior under the reduced state
bound.

This is an exact state-count and correctness result. No matched wall-time
benchmark was run for the quotient, so no timing ratio is claimed
`[pcc:unverified]`.

## Auxiliary-chain and fixed-variable planning

The maintained Rust module also exposes structural accounting for the index-
calculus use case. `auxiliary_chain_shape(m)` compares the direct
`S_(m+1)` equation with the standard chain of `S_3` constraints: the direct
per-variable degree is `2^(m-1)`, while the chained presentation has `m-2`
bridge-abscissa variables, `m-1` quadratic `S_3` constraints, and degree two
in every variable of each constraint. `variable_split_shape(m, f, d)` then
charges all `d^f` assignments when `f` signed factor-base variables are fixed
outside the residual chain. It refuses splits that leave fewer than two
factor-base variables.

For the target-root meet-in-the-middle implementation,
`target_split_frontier` enumerates every left/right split and reports exact
left states, nominal and negation-folded right states, setup states, and a
worst-case lookup bound. It marks the split chosen by the existing heuristic,
so a future benchmark can compare the heuristic with the complete structural
frontier without changing the search implementation.

The paired `isogeny-labs/cryptanalysis` integration in result PR #2162 implements
the corresponding executable branch: one or two public signed prefix terms
form a bridge point, and the residual is solved by the retained pair index.
Its exhaustive toy-field tests establish witness-existence parity and full
group replay for those branches. Neither the polynomial shape counts nor the
toy correctness checks measure wall time, relation yield, linear algebra, or
end-to-end ECDLP cost, so they do not establish a speedup.
`[pcc:unverified]`

### Canonical-prefix quotient and batching

`canonical_prefix_batch_plan` prices the executable continuation rather than
the ordered algebraic assignment space. With `K` negation-folded factor-base
columns, the `m=3` prefix set has `2K` signed terms. For `m=4`, commutativity
and explicit-cancellation rejection reduce the `4K^2` ordered signed pairs to
exactly `2K^2` canonical prefixes. The retained pair index constructs `K^2`
signed pair sums once. Prefix bridge points are also target independent and
are formed once; target-minus-bridge residuals are then processed in bounded
affine batches.

For the existing `K=58` structural example, this changes the two-fixed prefix
count from 13,456 ordered assignments to 6,728 executable canonical branches.
At eight targets and chunk size 64, the exhaustive route has 3,364 pair-index
setup additions, 6,728 prefix-bridge additions in 106 setup batches, 53,824
residual additions, and 848 residual batches. Hash probes, bitmap false positives, suffix witnesses,
full relation replay, relation yield, and linear algebra remain separate
obligations. These are exact source-level counts, not a wall-time result.
`[pcc:unverified]`

## Provisional benchmark evidence

The command below ran while six optimization worktrees shared five CPUs, so these
timings are retained as provisional and must not be promoted to final matched
claims:

```bash
./build/semaev_lab benchmark-target \
  --prime 1000003 --a 2 --b 3 --seed 6000285944033488934 \
  --min-arity 3 --max-arity 11 --bench-cases 50 --bench-repeats 10 \
  --output results/benchmark_target_batched_p1000003_provisional.csv
```

At degree 512, 50 validated cases and 10 repetitions measured:

| Targets | Hit/miss | One root | All-root membership | Target search | All / target |
| ---: | --- | ---: | ---: | ---: | ---: |
| 1 | miss | 1.132 us | 38.651 us | 12.363 us | 3.126x |
| 1 | hit | 1.137 us | 39.001 us | 12.345 us | 3.159x |
| 4 | miss | 1.129 us | 39.314 us | 20.684 us | 1.901x |
| 4 | hit | 1.131 us | 38.846 us | 19.581 us | 1.984x |
| 16 | miss | 1.180 us | 39.784 us | 39.834 us | 0.999x |
| 16 | hit | 1.268 us | 39.067 us | 35.777 us | 1.092x |

A smaller high-degree diagnostic used 20 cases and 5 repetitions:

```bash
./build/semaev_lab benchmark-target \
  --prime 1000003 --a 2 --b 3 --seed 6000285944033488934 \
  --min-arity 12 --max-arity 14 --bench-cases 20 --bench-repeats 5 \
  --output results/benchmark_target_batched_high_p1000003_provisional.csv
```

At degree 4096, one-target target search measured 9.156x (hit) and 10.098x
(miss) versus all-root membership. Four targets measured 4.307x to 4.918x.
The one-root path measured 1.472-1.475 us versus 319.734-326.443 us for all-root
membership on the one-target rows, a stage ratio of 217.186x-221.306x. These are
shared-CPU branch measurements, not end-to-end or final serial results.

## Accounting and limitations

- Timed paths begin with affine input points and already-lifted target points.
  Input square roots, sampling, and target construction are excluded.
- All-root membership includes root generation, sorting/deduplication, and binary
  searches. Target search includes half-table generation and hashing.
- A target hit may terminate early; hit timing depends on target and table order.
- Target search returns the first certificate, not every matching mask or root
  multiplicity.
- For large target sets the target algorithm performs more work than listing all
  roots. The benchmark explicitly retains these negative rows.
- The implementation is single-threaded and uses the existing generic affine
  field/group arithmetic. Fixed-field and projective optimizations are separate
  tracks and their gains cannot be multiplied without an integrated measurement.
- No end-to-end relation-generation or ECDLP timing was measured.

## Retained evidence

- `results/benchmark_target_p1000003_provisional.csv`: initial serial-probe design
- `results/benchmark_target_batched_p1000003_provisional.csv`: batched probes,
  degrees 2-512
- `results/benchmark_target_batched_high_p1000003_provisional.csv`: batched probes,
  degrees 1024-4096
- corresponding exact console logs under `results/raw/`
- `results/SHA256SUMS.target-search`: integrity manifest for all six evidence files
