# The Kummer tower's coset shift does not move the solving degree (t = 4..9)

Date 2026-12-13. Instrument `examples/pkm_tower_pilot.rs` at this branch, built
`cargo build --release --example pkm_tower_pilot`. Every number `[pcc:unverified]`.

## The question

`fn kummer` sets `let g = rng.gen_range(2..p)` and builds `V = {g·ζ^k}`, so the pilot's factor base
is a random **coset** of `μ_{2^t}`. The companion repository `lfd-summation-systems` takes its factor
base to be the **subgroup** `μ_{2^k}` itself, and this pilot's degrees have been read against that
paper's exact table as though the two were the same object. A summation polynomial is not
homogeneous under a multiplicative shift, so that was an assumption, and until this PR there was no
way to test it: `g` could not be set.

## The instrument change, and why it is behaviour-preserving

`--coset-g G` pins the representative. In `fn kummer` the random value is drawn either way:

```rust
let drawn = rng.gen_range(2..p);
let g = coset_g.unwrap_or(drawn);
```

so the RNG stream is identical with and without the flag. Two consequences, both checked below:
every committed command line runs exactly what it ran, and a pinned-`g` cell differs from the
default cell in `g` **alone** rather than in `g` plus every later draw.

**Identity check** (`id_a`, `id_b`, `id_c`; m = 2, t = 4, p = 786433):

| run | g | result |
|---|---|---|
| default | 503759 (drawn) | D = 4, 280 cols |
| `--coset-g 503759` | 503759 (pinned to the drawn value) | **identical in every field but wall time** |
| `--coset-g 1` | 1 | D = 4, 280 cols, and the **same `zeta` (144953)** as the default |

The third row is the point: same `zeta` means the stream stayed aligned, so the control isolates `g`.

## The result

m = 2, Kummer, `p = 786433`, tower control, one random target per cell, `--budget 3600`. The two arms
differ only in `g`.

| t | coset g | subgroup g | D coset | D subgroup | cols coset | cols subgroup | same ζ |
|---|---|---|---|---|---|---|---|
| 4 | 503759 | 1 | 4 | 4 | 280 | 280 | yes |
| 5 | 478672 | 1 | 4 | 4 | 606 | 606 | yes |
| 6 | 348826 | 1 | 5 | 5 | 2451 | 2451 | yes |
| 7 | 739116 | 1 | 5 | 5 | 5031 | 5031 | yes |
| 8 | 23053 | 1 | 5 | 5 | 9119 | 9119 | yes |
| 9 | 588699 | 1 | 5 | 5 | 14922 | 14922 | yes |

**Degree and column count agree at every depth measured**, with a different random coset at each
depth on one side and the subgroup itself on the other.

And the measured sequence reproduces the paper's exact subgroup table over the whole range
measurable here:

| t | measured D | paper's exact value at k = t |
|---|---|---|
| 4, 5 | 4 | 4 (its window is k ≤ 5) |
| 6, 7, 8, 9 | 5 | 5 (its window is 6 ≤ k ≤ 9) |

Six of six match. That is independent support for identifying the pilot's tower depth `t` with the
paper's depth `k`, in both presentations.

## What this does not establish

- **Depth 10 and above are unmeasured here.** Both t = 10 arms were **OOM-killed (exit 137)** on this
  15 GB host. The paper's table steps from 5 to 6 at k = 10, so the depth where the step happens is
  exactly the depth this host cannot reach. The recorded t = 12 cell carried 1.36 × 10⁹ dense
  entries and #7809's t = 14 attempts died at a 56.7 GB working set, so t ≥ 10 needs a much larger
  machine.
- **Agreement at depths 4 to 9 transfers nothing to depth 14.** Two sequences can agree at every
  depth in a shared window and still step at different depths afterwards. This is a same-depth
  consistency check, repeated at six depths; it is not a transfer of the paper's table.
- One curve and one random target per cell, one host, no independent replay. The arms are paired
  within a process and differ in `g` alone, which is what the comparison needs, but the absolute
  degrees rest on a single instrument.

## Deviations from the repository's standing rules, recorded rather than skipped

- **isolab-eks was not used.** AGENTS.md §9a makes it the default route for authorized x86 CPU
  experiments. Neither `aws` nor `kubectl` exists in this container, so the route is unavailable.
  The run is local. For a solving-degree measurement the result is a degree rather than a timing,
  so host isolation does not bear on it, but the deviation is a deviation.
- **Conductor was not available** (`conductor: command not found`), so scope could not be reserved
  before editing. Per `docs/CONDUCTOR.md` the hooks warn and let edits through.
- **No new resume checkpoint**: `scripts/checkpoint.sh init` reported `.resume/RESUME.md already
  exists`, from another session active in this repository today. I did not overwrite theirs.
- No `bench.record/v1`: this is a solving-degree measurement, not a performance benchmark, and no
  timing is claimed. Wall times appear in the raw rows only as run metadata.

## Replay

```bash
cargo build --release --example pkm_tower_pilot
# paired ladder, the two arms differing only in g
./target/release/examples/pkm_tower_pilot --p 786433 --kinds kummer --m 2 --controls tower \
  --t-min 4 --max-t 9 --planted 0 --random 1 --budget 3600 --out lad_coset.jsonl
./target/release/examples/pkm_tower_pilot --p 786433 --kinds kummer --m 2 --controls tower \
  --t-min 4 --max-t 9 --planted 0 --random 1 --budget 3600 --coset-g 1 --out lad_sub.jsonl
# identity check at t = 4: default, pinned-to-drawn, and g = 1
```

Raw rows: `lad_coset.jsonl`, `lad_sub.jsonl`, `id_a.jsonl`, `id_b.jsonl`, `id_c.jsonl`, hashed in
`SHA256SUMS`.
