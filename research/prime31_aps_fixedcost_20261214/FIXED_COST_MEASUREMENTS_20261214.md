# Fixed-cost lever measurements (2026-12-14)

Status: measured, [pcc:unverified]. Follows the draft amendment in
PR #8296 (pending merge). No frozen source changed: the frozen example is
untouched; the lib change is semantic-preserving and tested; the timing
instrument is a new example.

## Deliverables

1. **`lib.rs`: deterministic Miller–Rabin primality** replaces the trial
   division behind `check_curve`. The 12-base set {2,3,5,7,11,13,17,19,23,
   29,31,37} is proven deterministic for every n < 3.3·10^24, which covers
   all u64, so `prime()` returns exactly the old answer. Tests: exhaustive
   agreement with trial division on 0..20,000 plus curve constants,
   Mersenne boundaries, Carmichael numbers, prime powers and values near
   the u64 ceiling; lib suite 52/52, frozen example suite 27/27 pass.
2. **`examples/prime31_aps_source_timing.rs`** (new): the frozen example
   copied with thread-local phase timers on the V2 source path, a fused
   index-insertion variant, and a `--source-timing` panel (3 targets × 7
   seeds, parity-checked against the original walk).
3. **Evidence**: [FIXED_COST_EVIDENCE_20261214.json](FIXED_COST_EVIDENCE_20261214.json).

## Measurements (medians, shared host; 21 runs per variant)

Variant A (current law), V2 profile [384,384,16384]:

| phase | ms |
|---|---:|
| step table (64 joint jumps) | 0.054 |
| parts[0] walk | 0.030 |
| parts[1] walk | 0.027 |
| parts[2] walk | 0.603 |
| walk total | 0.722 |
| index build (`PackedXIndex::from_source`) | 0.076 |
| rational ordinates (768 sqrt) | 0.042 |

parts[2] is 83% of the walk. `check_curve` costs ~0.36 ms per cold call
with trial division (perf attribution: 6.68% of a `--parallel-row-panel`
loop, paranoid=-1), **0.0124 ms with Miller–Rabin**.

Variant B (fused index insertion during the parts[2] walk):

- with the `xs.contains` cross-check kept for exact parity: **slower** —
  the contains lookup costs about what the HashSet insert did.
- without it (verification-gated; cross-partition collisions would be
  accepted and caught by the signed-sum check): walk 0.676 ms vs A's
  0.656 + 0.076 index = 0.730 ms — a net **−0.05 ms only**. The per-point
  cost of the two insertion mechanisms is the same order. Held as a
  fallback; the parity-semantics change is not worth 0.05 ms.

Parity: 21/21 exact in both variants (no cross-collision occurred in the
panel; the checker would have classified exceptions separately).

## Lever stack against the ~0.78 ms native gap

| lever | effect | status |
|---|---|---|
| `check_curve` Miller–Rabin | −0.35 ms per cold call, **both arms** (absolute-cost win, not a gap lever) | landed, tested |
| fused index insertion | −0.05 ms, parity-semantics change | measured, held |
| early ordinates / parts[0,1] overlap | ≤ −0.04 ms | needs threading work |
| coefficient precomputation during the walk | unknown — needs the consumption-phase split (how much of the 0.43 ms span is coefficient work vs sqrt vs probe) | next measurement |
| window4 jumps (November 24Q panel) | −5.3% aggregate (`candidate_over_binary_ratio` 0.947, AA drift 0.0007) | needs a parity screen on the V2 path |
| parts[2] walk floor | ~0.55 ms — the method's actual work | no shallow lever |

**Conclusion.** Shallow levers recover only ~0.1 ms of the 0.78 ms native
gap; the `check_curve` fix is the immediate win and lands now. Closing the
gap needs the consumption-phase split, a window4 parity screen, or a better
walk — each its own experiment with admission. The V2 result stands until
a V3 panel is registered.

## Reproduce

```sh
cargo test --locked --release --lib                       # 52 passed
cargo test --locked --release --example prime31_aps_one_relation   # 27 passed
cargo build --locked --release --example prime31_aps_source_timing
target/release/examples/prime31_aps_source_timing --source-timing
# perf attribution (needs perf_event_paranoid <= 1):
perf record -q -- sh -c 'for i in $(seq 1 19); do \
  target/release/examples/prime31_aps_one_relation --parallel-row-panel 4 \
  < research/prime31_aps_parallel_20261125/heldout_v2_public_targets.json \
  > /dev/null; done'
perf report --sort sym --percent-limit 0.8
```
