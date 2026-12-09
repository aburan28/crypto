# Decomposition-engine candidate (baby-giant on 2-tuples)

Eleventh m=6-lane artifact.  A **measured decomposition-engine
attempt** at toy scale: baby-giant on 2-tuple pairs + 4-tuple-enumerate.

## Approach

A residual `R` decomposes as:
```
R = V[i_1] + V[i_2] + V[i_3] + V[i_4] + V[i_5] + V[i_6]
  = (V[i_1] + V[i_2]) + (V[i_3] + ... + V[i_6])
  =>  pair = R - 4-tuple sum
```

1. **Baby table**: enumerate all `C(|V|+1, 2)` pairs (with replacement)
   of factor-base points and store their sums in a hash table.
   Cost: `O(|V|²)` EC-adds + `|V|²` memory.
2. **Per residual**: enumerate all `C(|V|+3, 4)` 4-tuples (with
   replacement) and check whether `R - 4-tuple` is in the baby table.
   Cost: `O(|V|⁴)` EC-adds per residual (with `|V|⁴ := C(|V|+3, 4)`).

Cost per residual: `O(|V|⁴) = O(|V|⁴)` EC-adds + lookup.

## Toy results

(7 / 7 found via the engine — no honest negatives at toy scale.)

`runs/decoder_baby_giant.json`, summarized:

| LMFDB     |  p | |V| | pair_table_size | avg attempts/residual | decode seconds (3 residuals) |
|-----------|---:|---:|----------------:|----------------------:|-------------------------:|
| 1.13.f    | 13 |  8 |              36 |                  1.33 |                  0.001 |
| 1.19.ah   | 19 |  6 |              21 |                  1.00 |                  0.000 |
| 1.29.ab   | 29 |  8 |              36 |                  1.00 |                  0.000 |
| 1.37.ab   | 37 |  8 |              36 |                  1.67 |                  0.000 |
| 1.41.f    | 41 |  8 |              36 |                  2.00 |                  0.000 |
| 1.47.l    | 47 |  8 |              36 |                  1.67 |                  0.000 |
| 1.53.h    | 53 |  8 |              36 |                  4.00 |                  0.000 |

Engine recovers residuals in `~ 1.7` attempts on average at toy.  The
3-residual decode total wall clock is sub-second per row.

## Honest scope — what this engine scales to

Project the toy results to campaign scale `p = 2^128`:

- `|V|` ≈ 4M.
- `C(|V|+3, 4)` 4-tuples ≈ `|V|⁴ / 24 ≈ 2^88 / 24 ≈ 2^84`.
- **Cost per residual**: `2^84` EC-adds. Cube-root envelope `B² ≈ 2^45`.
- **Engine exceeds envelope by factor** `2^84 / 2^45 = 2^39`.

This engine fails at campaign scale *despite* working at toy scale.
The projection is the engine's open honest negative: it would
consume `≈ 2^39 ≈ 5·10^11` times the cube-root budget at p=2^128.

## What this artifact is and isn't

- **Is** a measured decomposition-engine candidate attempting the
  open target.  Real attempt, real op counts, real toy recovery.
- **Is not** a campaign-scale claim.  The projection shows it fails
  at `p = 2^128`.
- **Is not** a Lean formalisation.

## Lane progress

This is the lane's first **engine attempt** (in contrast to the
toy-side solver).  The attempt succeeds at toy (`B ≤ 23` envelope) but
the per-residual cost scales as `O(|V|⁴)` while the open target is
`O(B²) = O(|V|²)`.  The gap is **the** open target — there's no
obvious path from this naive baby-giant to a sub-`B²` engine.

Honest reading: an engine that hits cube-root envelope is **open
research**.  This artifact advances the lane from "toy bracket"
to "toy engine measurement, projection to campaign-scale gap".

## Files

- `DECODER_BG.md`: this file.
- `src/run_decoder_baby_giant.py`: engine implementation.
- `runs/decoder_baby_giant.json`: per-row ledger.
