# Protocol v1 — genus-2 split isogeny classes (HECDLP)

Frozen before the census. Policy `isogeny-labs/experiment-seeds/v1`.
Study id `hecdlp_bad_isogeny_class_20261209`. Every number `[pcc:unverified]`.

Authorized scope: public toy primes `p ∈ {5,7,11,13,17,19,23,29,31}` only.
No operational curve, wallet, or third-party key. This is a Honda–Tate
classification of Jacobian isogeny classes, not a discrete-log solver and
not a matched-ρ comparison.

## Question

The latest HECDLP isogeny leads in this repository are:

1. Genus-3 affine `(2,2,2)` evaluation on points (**P2 / O5**), already in
   flight as round-2 native work. This study does not duplicate that lane.
2. Genus-3 prime-order Jacobians **cannot split** (obstruction O1): a prime
   `#J` is not a product of two integers `> 1`. A “bad class” for g=3 is a
   *model* change (hyperelliptic → plane quartic) inside a still-simple
   class, not an `F_p`-split abelian variety.
3. Genus-2: an `F_p`-isogeny class **is** bad for HECDLP when the abelian
   surface is `F_p`-isogenous to `E1 × E2`. Then Jac-DLP reduces to two
   elliptic DLP instances of size `∼p`, against generic Jac cost `∼p`.
   Split vs simple is a Honda–Tate invariant of the Weil polynomial, so it
   cannot be created or destroyed by walking the class.

This census asks which toy genus-2 classes are split, and whether the
classical even-sextic `(2,2)` family supplies an explicit witness inside
those classes.

## Hypotheses (falsifiable)

- **H1 (positive control).** Every smooth even-sextic
  `y² = x⁶ + A x⁴ + B x² + C` over `F_p` (`p > 3`, squarefree, both
  quotient cubics squarefree, `C ≠ 0`) has Jacobian `F_p`-isogenous to
  `E1 × E2` with
  `E1: Y² = X³ + A X² + B X + C` and
  `E2: Y² = C X³ + B X² + A X + 1`.
  The Weil polynomial of `Jac(C)` factors as
  `(T² − t1 T + p)(T² − t2 T + p)` with `ti = p+1−#Ei(F_p)`, and
  `#J(F_p) = #E1(F_p) · #E2(F_p)`. **Any mismatch is a stop.**
- **H2 (class invariant).** On exhaustive odd quintics, the split bit is
  constant on each `(t,s)` class. **A mixed class is a stop.**
- **H3 (witness intersection).** At exhaustive `p`, some split quintic
  classes contain an even-sextic model with the same `(t,s)` (explicit
  `(2,2)` witness). Some split quintic classes may not; those stay split
  (still bad) without an even-sextic model in the census.
- **H4 (A/A).** Independent SplitMix64 arms A and B, 2000 accepted
  squarefree quintics each at `p ∈ {17,19,23,29,31}`, yield split *rates*
  whose absolute difference is `< 0.05` at every `p`. A larger gap is
  labelled noisy sampling, not a class finding.

## Split test (fixed before data)

For a smooth genus-2 model, exact `#C(F_p)=N1` and `#C(F_{p²})=N2`:

```
a1 = N1 − (p+1)          # = −t
a2 = (a1² + N2 − p² − 1) / 2
t  = p+1 − N1
s  = a2
#J = 1 + p² + (p+1) a1 + a2 = (N1² + N2)/2 − p
```

Newton integrality: `a1² + N2 − p² − 1` even. Failure skips the model.

Disc `Δ = t² − 4(s − 2p)`. Split as `E1 × E2` over `F_p` iff `Δ` is a
square, `(t ± √Δ)` even, and `t1,t2 = (t ± √Δ)/2` satisfy Hasse
`ti² ≤ 4p`. Otherwise simple (or “algebraic factor, not Weil”, counted
separately and not called split).

Quintic `N1` includes one point at infinity; monic even-sextic `N1`
includes two (leading coefficient `1` is a square). `F_{p²}` square test:
`z` is a square iff `Norm(z)` is a square in `F_p`.

## Arms, seeds, PRNG

Master seed (hex) is SHA-256 of the UTF-8 study id
`hecdlp_bad_isogeny_class_20261209`. Child seeds are SHA-256 of
`master_bytes || 0x00 || tag` for tags `armA`, `armB`, `holdout`.
Stream key = first 8 bytes of the child digest, unsigned big-endian.
PRNG = SplitMix64, wrapping increment `0x9E3779B97F4A7C15`, as in
`research/g3_222_lead_review_20261202/census/`. Exact hex is in
`seeds.json`. Exhaustive cells use no PRNG. Sampled cells draw monic
quintic lower coefficients uniformly in `F_p` until squarefree.

- Arm A / Arm B: independent streams, same public `p` list, 2000 accepted
  curves each. Pairing is by index: the `i`-th accepted curve of A is not
  required to equal B’s; the compared statistic is the split rate.
- Holdout: 200 accepted quintics at `p=31` only, unused for any threshold
  choice (none is tuned).

## Cells

| cell | models | primes | method |
|:--|:--|:--|:--|
| E | even-sextic `(A,B,C) ∈ F_p³` | 5..31 | exhaustive, skip singular |
| Q | monic quintics | 5,7,11,13 | exhaustive, skip singular |
| S | monic quintics | 17..31 | 2000 / arm, two arms |
| H | monic quintics | 31 | 200 holdout |

No wall-clock claim. Counts are the result. Isolation is not required.

## Falsification / stop

- H1 mismatch, or H2 mixed class: stop, treat as a counting defect.
- Zero even-sextic splits at all listed `p`: unexpected, stop.
- Do not relabel a simple class as bad. Do not claim a Jac-versus-rho ranking.
- Do not mint a `PCC-*` id (no coordinate-input evaluator).
- Do not edit `research/g3_affine_isogeny_points_20261202/` or the P2
  round-2 lane.

## Replay

```
cargo test --manifest-path research/hecdlp_bad_isogeny_class_20261209/Cargo.toml --release
cargo run --release --manifest-path research/hecdlp_bad_isogeny_class_20261209/Cargo.toml -- --out research/hecdlp_bad_isogeny_class_20261209
```

A second run must byte-match `receipts/census.json` on all count fields.
The PDF and SVG are generated from that receipt.

## What a result is allowed to say

A split class at these toy primes is a Honda–Tate classification with an
optional even-sextic witness. It is not an algorithm for HECDLP, not a
transfer of a logarithm on a cryptographic curve, and not evidence about
genus 3. Genus-3 remaining lead: P2 (evaluate `Φ` on points).

## Sources checked

- KB wrapper: `scripts/research-kb` is a bash dispatcher; this runtime has
  no `RESEARCH_KB_BIN` and no `research-kb` MCP. Fallback: repository
  paths below. Receipt: **KB unavailable**.
- `research/weak_isogeny_classes_20261013/REPORT.md` — weak set = union of
  weak *classes*; Smith square conditions are **not** class invariants.
- `problems/smith-kernel-isogeny-class-walk.md` — open g=3 hyperelliptic
  walk; this study does not close it.
- `research/g3_affine_isogeny_points_20261202/{OBSTRUCTION,THEORY,FOLLOWUPS}.md`
  — O1 (prime-order g=3 cannot split), P2 open.
- `research/hecdlp_smith_isogeny_20261116/NOTES.md`,
  `research/g3_222_lead_review_20261202/README.md`.
- `research/hecdlp_point_splitting_g2_20261204/src/curve.rs`
  `certified_jacobian_order` — Newton `(N1,N2) → (a1,a2,#J)`.
- Honda–Tate / Waterhouse: `F_p`-isogeny class of an abelian variety is
  determined by the characteristic polynomial of Frobenius.
- Cassels–Flynn / Galbraith: even-sextic `(2,2)` quotients `E1, E2` as
  above.

[pcc:unverified]
