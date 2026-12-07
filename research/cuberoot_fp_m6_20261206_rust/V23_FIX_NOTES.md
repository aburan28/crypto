# v23 — shadowing bug fix

Twenty-third m=6-lane artifact.  Captures the v23 finding as a
companion piece to HONEST_V6.md (the v6 measured-negative log).

## Symptom

After v20 added `B_min_for_|V|>=8` and `|V|at_B_min` fields to the
JSON output, the Rust runner's per-row output had subtle
inconsistencies that became visible once the comparison script's
v23 byte-field extension rolled in.

Pre-fix, every row's `B` and `B_min_for_|V|>=8` field read the
curve's `b` coefficient instead of the chosen minimal B:

```
p=13: py=11 rs=2  (curve b=2 shadowed into B_min slot)
p=19: py=19 rs=2
p=29: py=17 rs=11
p=37: py=23 rs=5
p=41: py=15 rs=5
p=47: py=10 rs=4
p=53: py=15 rs=8
```

## Root cause

In `src/main.rs::run_once`:

```rust
fn run_once(rng_state: &mut u64, p: u64, a: u64, b: u64, r: u64, ...) -> serde_json::Value {
    let curve = CurveFp::new(p, a, b, r, generator);
    let (b, v_at_b_min) = minimal_b(&curve, 6, 2);   // ← shadows param `b`
```

The destructure on line 121 rebound the name `b` to the chosen
B_min.  Subsequent JSON writes:

```rust
json!({
    "p": p, "a": a, "b": b, "r": r,
    "B": b,
    "|V|": v.len(),
    "B_min_for_|V|>=8": b,
    "|V|at_B_min": v_at_b_min,
```

now wrote the shadowed value (`b_min`) for the `B` and
`B_min_for_|V|>=8` slots.  The `b` field itself was correct
(the original parameter) by coincidence.

## Fix

```rust
let (b_min, v_at_b_min) = minimal_b(&curve, 6, 2);
...
"B": b_min,
"B_min_for_|V|>=8": b_min,
```

Now `b` stays bound to the curve parameter and `b_min` to the
chosen B.  No name shadows.

## How the bug was found

The 23rd-artifact **plan** was: extend `cmp_python.py` with a
per-row byte-equality check on stable fields.  Adding
`B_min_for_|V|>=8` to the check list surfaced every row having a
discrepancy.  Diagnosis followed: the 7 / 7 divergences immediately
flagged a Rust-side bug.

## Verification

After the fix, all 7 / 7 rows byte-equal at every stable field:

```
$ python3 src/cmp_python.py
matched verdict: 7/7
matched decoded: 7/7
byte-fields all good: 7/7
```

Per-row final state:

| Curve | a | b | r | B | B_min | \|V\| | cube |
|---|---|---|---|---|---|---|---|
| 1.13.f | 0 | 2 | 19 | 11 | 11 | 8 | 2 |
| 1.19.ah | 0 | 2 | 13 | 19 | 19 | 6 | 3 |
| 1.29.ab | 1 | 11 | 29 | 17 | 17 | 8 | 3 |
| 1.37.ab | 0 | 5 | 37 | 23 | 23 | 8 | 3 |
| 1.41.f | 1 | 5 | 47 | 15 | 15 | 8 | 3 |
| 1.47.l | 1 | 4 | 59 | 10 | 10 | 8 | 4 |
| 1.53.h | 1 | 8 | 61 | 15 | 15 | 8 | 4 |

## Honest scope

- Output-parity hardening, with a real bug fix.
- Lane's m=6 decomposition-engine target stays **OPEN**.
- The v23 fix is the second measured-and-corrected regression in
  the lane (after v6's measured-negative revert).

## Forward note

Future contributors should keep `cmp_python.py`'s byte-field
extension up to date: any new field that should be byte-equal
across Python and Rust should be added to `BYTE_FIELDS` and
matched against the expected value.  RNG-driven fields stay in
qualitative-match.
