
## Appendix F (2026-12-02): the obstruction, machine-checked

`Obstruction.lean` (Lean 4 core, no Mathlib) proves the arithmetic and
combinatorial core of Appendices D–E. All five theorems audit to
`[propext, Quot.sound]` — no `sorryAx`.

| theorem | statement |
|---|---|
| `min_le_half` | `a + b ≤ B → 2 * min a b ≤ B` |
| `fooling_witness` | for every `m ≥ 1` there is an instance with total budget `4m` satisfying `a + b ≤ 4m` and `2t + 2 ≥ min a b`, yet `2t < 4m` — the fooling-set technique cannot force `t ≥ B/2` |
| `support_witness` | same for the support/size technique (`s ≤ B`, `3t + 2 ≥ s`, `2t < B`) |
| `support_combine` | `2t + 2 ≥ m → m + t ≥ s → 3t + 2 ≥ s` |
| `rectangle_core` | `4 * (x * y) ≤ (x + y)^2` (AM–GM behind `m ≤ k s^2 / 4`) |

Reproduce with `lean Obstruction.lean` (Lean 4.36, `import Init.Omega`).
