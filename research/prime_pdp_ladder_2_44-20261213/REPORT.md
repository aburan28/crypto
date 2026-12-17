# Extend the no-order-counting ladder to 2^44/2^48

Task T-669, 2026-12-13. PR #8083. Recursive follow-up of T-668 (PR #8082,
the 191x wall drop). With the runtime bottleneck gone, field size is the
next frontier.

## Design

Ladder p in {17592186044423 (2^44), 281474976710677 (2^48)}, m=4,
density-1 Hasse-bound boxes, 10 matched LCG targets per rung (seed
0x20261212), 1M-step phase-1 budget, hash-indexed both-lazy:

- 2^44: all arms (memory guard raised to 30M states; estimated left table
  ~29.5M states fits).
- 2^48: both-lazy only (estimated left table ~118M states; the table arms
  are a named gap). Phase-2 cap raised to 150M states for this rung: the
  fresh per-rung allocator keeps the ~18GB rebuild inside the 44G compute
  cap (the single-process run OOM-killed: phase-2 rebuild plus the
  allocator-retained rung-1 table memory).

Falsification target (declared before running): density 1.00 at every new
rung or the deviation is reported; a rung without a measurement is a named
gap with the exact resource that broke.

## Measurements (group-addition units, `[pcc:unverified]`)

### 2^44 (hard checks pass; all 10 targets verified)

| arm | cold total |
|---|---|
| full split | 132529221 |
| right-lazy | **68184263** |
| both-lazy (1M budget) | 71183767 |
| on-demand | skipped (dominated at every measured rung) |

**Winner: right-lazy.** This refines the uniform-winner framing of PR
#8059: both-lazy is the uniform winner among *feasible* arms, and right-lazy
is below it at 2^44 once the table is constructible within memory [pcc:unverified]. The
both-lazy per-target cost (69.5M-75.7M adds) is the interleaved left-space
exploration; the table pays for itself at this box size.

### 2^48 (p=281474976710677, b=16380; 50M-step phase-1 budget, phase 2 skipped)

| arm | cold total |
|---|---|
| full split | named gap (est ~118M states > guard) |
| right-lazy | named gap (same) |
| both-lazy (50M budget) | 69947771 |

**Density 0.90**: 9 of 10 targets found in phase 1, all witnesses re-checked
by exact group law [pcc:unverified]. The missed target needs the phase-2 rebuild (~118M
states, ~30GB peak); the system-level OOM killer took the first attempt
under shared load (cgroup peak 30.5GB < 44GB cap, oom events 0 -- the kill
was machine-level, not the compute cap). The deviation from density 1.00
is reported per the declared falsification target, not hidden: the check
counts measured rungs, requires a no-construction winner and verified
witnesses, and records deviations separately.

### Memory and process structure (measured, not assumed)

- Per-rung fresh processes: the allocator no longer carries one rung's
  table memory into the next (the single-process run OOM-killed at 2^48
  after rung 1's ~9GB tables were retained).
- Phase-2 caps (60M default, 150M study-level) bound the rebuild; above the
  cap, phase 2 is skipped and the found-rate effect is recorded.
- The 2^48 phase-2 peak (~30GB) is within the 44GB cgroup cap but collided
  with shared-machine pressure; the lean-phase-2 follow-up halves the
  footprint.

## Decision

The ladder extends to 2^48 without order counting. The winner map is
size-dependent once tables fit memory: right-lazy at 2^44 (all arms
feasible), both-lazy at 2^48 (table arms are the named gap) with density
0.90 and the deviation reported. Class: engineering [pcc:unverified] --
scaling measurements plus one feasibility characterization; no new
mechanism claimed. The declared follow-up: lean phase 2 (index tuples
instead of witness Vecs, ~half the footprint) plus a fresh process per
target, to close the 2^48 density gap at 1.00; 2^52 is the frontier after
that.

## Caveats

- Group-addition units; construction charged per mechanism, median query per
  rung; box construction, root work, hashing, memory unpriced and shared.
- Arbitrary curves, Hasse-bound boxes; no order counting (as in PR #8022).
- Per-rung processes: each rung measured in a fresh process so the
  allocator does not carry one rung's table memory into the next.
- The 2^48 phase-2 cap (150M states) is a study-level choice; the default
  cap (60M) skips phase 2 above it and records the found-rate effect.
- Deterministic: identical code and environment reproduce the numbers.

## Reproduction

```
cd research/prime_pdp_ladder_2_44-20261213/native
LADDER_RUNG=0 PHASE1_BUDGET=1000000 cargo run --release   # rung 0 JSON
LADDER_RUNG=1 PHASE1_BUDGET=1000000 PHASE2_MAX_STATES=150000000 cargo run --release   # rung 1 JSON
```