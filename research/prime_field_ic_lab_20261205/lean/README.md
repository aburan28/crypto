# Lean no-go: associative bilinear group laws need dimension ≥ 525,165

`GLNoGo.lean` is the Lean 4 / Mathlib source for the structural obstruction in
`../GL_OBSTRUCTION.md`.

## What it proves

- `GLNoGo.order_dvd_card_GL`: a group of prime order `n` that embeds in
  `GL_d(F_p)` satisfies `n ∣ |GL_d(F_p)|` (Lagrange).
- `GLNoGo.not_dvd_gl6`: for `p = 0xFFEE3`, `n = 0x1006DB`,
  `n ∤ |GL_6(F_p)|`.
- `GLNoGo.no_gl6_embedding`: no injective group homomorphism from the
  order-`n` group into `GL_6(F_p)`.
- `GLNoGo.ord_20bit`: `ord_n(p) = 525165`, by the standard minimal-order
  certificate `orderOf_eq_of_pow_and_pow_div_prime`.

## Build

The source is written against Mathlib pinned at Lean `v4.35.0` (the
`fast-ecdlp/lean` pin). In a project with that Mathlib:

```sh
lake env lean ECDLP/GLNoGo.lean
```

## Audit (2026-12-05)

The checked copy reported:

- `GLNoGo.order_dvd_card_GL` depends on
  `[propext, Classical.choice, Quot.sound]` — axiom-clean.
- `GLNoGo.no_gl6_embedding` depends on the same three plus the
  `native_decide` certificates for the numeric checks.
- `ord_20bit` depends on the three plus its `native_decide` certificates.

## Caveat

The temporary checkout used for the audit was removed by the environment
during a restart. This file is the checked source recreated from that working
copy; it has not been recompiled in this repository. The theorem statement and
the audit transcript are recorded here; treat the artifact as
`[pcc:unverified]` until re-run in a pinned Mathlib checkout.
