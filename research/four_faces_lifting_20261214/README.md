# Four Faces of Lifting for the ECDLP — Rust port (Global Nontorsion Lifts)

Rust port of the assertion-checked SageMath reproduction of *The Four Faces of Lifting
for the ECDLP* — Global Nontorsion Lifts (slides 16–23).  The Sage original is
archived in `sage_reference/` (script, checked run output, notes).

## What this is

A scoped demo port — no PCC claims, no measurements.  It reproduces every
*mechanical* claim of the slides in pure Rust (exact rational arithmetic via
`num-bigint`/`num-rational`), with every claim asserted in code:

- **§1 (slide 17)** — the easy lift of `E : Y² = X³ + 23X + 11 (mod 257)`
  through `S = (7,1)`, `T = (110,15)`: the 2×2 linear system gives
  α = −5186/103, β = 36096/103, i.e. `Ê : Y² = X³ − (1330433/103)X +
  9277805/103` — exactly the slide's curve; the p-adic deformation and the
  point reductions are asserted.
- **§2 (slide 18)** — the general method:
  - Weierstrass-coefficient-indeterminate lift of 5 combinations
    `Q_i = a_i S − b_i T` (linear algebra over ℚ, deformation-checked);
  - the 10-coefficient cubic lift through 9 combinations (9×10 kernel over
    ℚ, rescaled to ≡ E mod 257), then the smooth cubic → Weierstrass
    conversion (pencil of lines through the origin → double cover
    `w² = Δ(s)` → monic/depressed quartic → classical transformation, both
    the generic and the degenerate `c₁ = 0` branch) with the isomorphism
    φ : C → E′ sending the origin to O;
  - relation search among lifted points with an F_p filter
    (`Q_i = m_i S ⇒ Q̂_j = k Q̂_i forces m_j ≡ k m_i (mod 83)`, so one or two
    scalar multiplications per pair instead of 2·kmax);
  - the ECDLP step: a relation `Σ nᵢQᵢ = O` gives
    `(Σnᵢaᵢ)S = (Σnᵢbᵢ)T`, checked in E(F_p), and extracts m.

  Results: a constructed dependent lift (opposite pair mod p forces
  `x₀a₁ + a₃ = −p`, hence `Q̂₄ = −Q̂₃` exactly over ℚ) yields
  **T_easy = 59·S**; twelve random seeds give independent lifts (Masser's
  obstacle); the 9-point cubic lift is independent as well.
- **§3 (slides 20–21)** — the hard lift: the slide's huge rational point T̂
  is checked on `Ê : Y² = X³ + 23X − 503`, `T̂ = 5·Ŝ`, and
  `T̂ mod 257 = (140,71) = 5S`.
- **§4 (slide 22)** — the bit-size obstacle: `53·Ŝ` has 2569-digit
  coordinates (matching the Sage run), and the O(p²)-bits scaling is stated.
- **§5 (slide 23)** — the four-faces summary.

## What stays in Sage

Canonical heights (Néron–Tate) and the Gram-matrix independence verdicts need
PARI-class descent (`E.height_pairing_matrix`); they are checked in the Sage
reference (`sage_reference/four_faces.sage`, output in
`sage_reference/final_output.txt`: det = 49.2129… > 0 for the slide-17 lift,
h(T̂)/h(Ŝ) = 25 = 5², ĥ(53Ŝ) = 53²ĥ(Ŝ)).  The Rust demo prints where the Sage
verification lives.

## Run

```
cargo run --release                 # the full slide-by-slide demo
cargo run --release -- --selftest   # synthetic conversion checks
```

Standalone crate — deliberately not a member of the root workspace.  Offline
build works from the cached registry (`cargo build --offline --release`).

## Files

- `src/main.rs` — demo driver + selftests (homomorphism, j-invariant, torsion)
- `src/ec.rs` — F_p short-Weierstrass and ℚ general-Weierstrass group laws
- `src/linalg.rs` — exact ℚ linear algebra (square solve, nullity-1 kernel, 3×3 inverse)
- `src/lifting.rs` — the lifting machinery + cubic→Weierstrass conversion
- `src/poly.rs` — minimal univariate/ternary polynomial arithmetic
- `src/rng.rs` — deterministic PRNG (reproducible seeds)
- `demo_output.txt` — the checked run output (EXIT 0)
- `sage_reference/` — the SageMath original being ported