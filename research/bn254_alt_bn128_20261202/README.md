# BN254 (alt_bn128): the "BN254 For The Rest Of Us" parameters, checked

Source: [BN254 For The Rest Of Us](https://hackmd.io/@jpw/bn254), read 2026-12-02.
Curve: Ethereum's BN254, the BN curve y² = x³ + 3 with x = 4965661367192848881.
It is the curve behind EIP-196/197, libff `alt_bn128` and py_ecc `bn128`.
Standing: [pcc:unverified]. These are catalogue facts only: no attack and no speed claim.

## Result

- The native checker passes **43 of 44** checks (`results.json`). It recomputes every numeric
  claim on the page from x alone. It also checks the constants in EIP-196, EIP-197
  (field modulus, group order, G2 generator) and libff `alt_bn128.sage` (parameter in hex,
  G2 cofactor polynomial).
- **The one failure is expected and is a typo on the page.** The page writes
  `V = 6x^2 + 4 + 1`. The CM relation 4p − t² = 3V² holds for **V = 6x² + 4x + 1**. The
  numbers the page derives with V (the twist order and its sign) are correct.
- **p and r are proved prime**, by Brillhart–Lehmer–Selfridge (1975, Thm 5) from a
  partial factorisation of N − 1. Each factor used is proved prime by deterministic
  Miller–Rabin below 3.3·10²⁴. Both values also pass BPSW.
- **The twist order is confirmed by testing three fixed points (x = k + u) against all six
  sextic-twist orders.** Only the page's #E′(F_p²) = (p − t + 1)(p + t − 1) = r·c₂ kills the test
  points. Of the six orders, exactly two are divisible by r: E itself and E′.
- **The G2 test ψ(P) = [6x²]P works on both sides.** It accepts a cofactor-cleared point
  and the EIP-197 generator. It rejects three points outside G2, and a G2 point plus a
  nonzero point of order dividing c₂.
- **The pairing behaves as the page says.** The optimal ate pairing (loop 6x + 2 =
  29793968203157093288, plus the two Frobenius lines, final exponent (p¹²−1)/r) is
  non-degenerate, lands in μ_r and is bilinear for seeded a, b.
- **An independent implementation agrees on all 16 checks** (`cross_check_arkworks.json`).
  arkworks `ark-bn254` 0.5.0 matches on p, r, x, the NAF of 6x + 2, D-type twist, b′,
  the Frobenius twist constants and both generators. Its G2 generator is the EIP-197
  generator. Its pairing equals ours raised to k = 2x(6x² + 3x + 1) mod r. That k is
  arkworks' documented final-exponentiation multiple, the same in both cases and on
  arkworks' own Miller value, and it is prime to r.

## Catalogue change

The registry entry `bn/bn254` (std-curves import) is a **different** curve. It is
Nogami et al., ePrint 2010/429, with p = `0x2523648240000001…13` and b = 2. The page warns
about this mix-up. The Ethereum curve was missing, so this change adds
`docs/curves/standards/supplemental.json` record `eip-197/alt_bn128` (category `bn`) and
regenerates the native registry. Both curves stay in the catalogue under their own names.

Regenerated with the native tools:

- the standards registry and coverage (266 source records, 259 imported);
- the merged `docs/curves/registry.json` and `src/cryptanalysis/curve_aliases.json`;
- the cover certificates (`curve_cover_check`: 33,874 verified);
- the cover-catalog manifest (slug `icv1-fp254-t147946756881789318990833708069417712967-7d3427c7`, count 2,575);
- `traits.json`;
- `jacobian-transfers.json` and its table.

The trait record built by `curve_traits` agrees with the checker on its own terms. The
Frobenius discriminant is −3·V² with V = 59 · 2507572150538802017130446670138798449 =
6x² + 4x + 1, and End(E) is the maximal order Z[ζ₃] (status `probable`, as the tool reports it).

## Files

| File | What |
| --- | --- |
| `native/` | Standalone Rust crate (does not link the crypto library). `verify` writes `results.json`; `cross-check-arkworks` (feature `arkworks`) writes `cross_check_arkworks.json`. |
| `results.json`, `cross_check_arkworks.json` | Every check: the claim, the computed value, the verdict. Seeds 20261202 and 20261203. Scalars are SHA-256-derived from the seed. |
| `render.py` | Layout only: draws `map.svg` and writes `REPORT.typ` from the two JSON files. |
| `REPORT.typ`, `REPORT.pdf`, `map.svg` | The report and its figure. |

## Reproduce

```sh
cd native
cargo test --release
cargo run --release --bin verify -- --out ../results.json                  # about 20 s; exit 0
cargo run --release --features arkworks --bin cross-check-arkworks -- --out ../cross_check_arkworks.json
```

Reruns produce byte-identical JSON. Checked twice on 2026-12-02: `results.json`
SHA-256 `d399be5d…f430`, `cross_check_arkworks.json` SHA-256 `c49bfaad…1f18`.

## Not established here

- The page says BN254 dropped from 128-bit to about 100-bit security after Kim–Barbulescu
  exTNFS (ePrint 2015/1027). This study does not re-derive that estimate. For the lab's
  earlier model-dependent recost (SexTNFS 2^99 with memory free, 2^123.7 to 2^148.5 with
  memory charged), see
  `research/lead_sweep_20261110/LEAD-TRF-pairing-target-field-recost/` [pcc:unverified].
- py_ecc was also compared during development; its pairing matched this checker's
  coefficient for coefficient (k = 1). That comparison was a Python script, so under
  AGENTS.md ("Implementation language: no Python") it is not part of the deliverable.
  The native arkworks cross-check replaces it.

## Sources checked

The research-kb MCP server and CLI are not available in this container (`scripts/research-kb`:
no executable). As a fallback, I searched the repositories by grep. Prior BN254 material:
`docs/ECDLP_ATTACK_MATRIX.md` line 177, `src/cryptanalysis/p256_structural.rs` (alt_bn128 p
and r as a structural example), `research/lead_sweep_20261110/LEAD-TRF-pairing-target-field-recost/`
and cryptanalysis `suite/docs/ECDLP_ATTACK_MATRIX.md`. None of them catalogues the curve or checks
the page's parameters.
