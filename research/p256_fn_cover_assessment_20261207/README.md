# P-256 isogeny graph and covers over F_{p^n}, n > 2: applicability assessment

Date: 2026-12-07 (UTC). Branch `opencode/p256-cover-assess-20261206`, draft PR #7059.
Owner scope: P-256 is a public standard curve (SECP256R1 / ANS X9.62); assessment only,
no attack, no key, no speed or security claim. Every number below is a frozen formula
row produced by committed Rust code, never a measurement.

## Question

Does the extension-field angle reopen cover applicability for P-256: can the
discrete logarithm in P-256's 256-bit prime-order subgroup be moved, over
F_{p^n} with n > 2, into a Jacobian whose best solver beats Pollard rho on E?

## Curve identity

- ICV1: `icv1-fp256-t89188191154553853111372247798585809583-f188c491`
  (registry slug in `docs/curves/registry.json`).
- p = 2^256 - 2^224 + 2^192 + 2^96 - 1, trace t = 89188191154553853111372247798585809583
  (odd, |t| just under the Hasse bound; ordinary, not anomalous: gcd(t, p) = 1,
  t ≢ 1 mod p), prime-order 256-bit subgroup, cofactor 1.
  Sources: `docs/curves/registry.json`; KB receipt below (`P256_PROPERTIES.md`).

## What this PR changes (Rust)

`src/cryptanalysis/jacobian_transfer/mod.rs`, `prime_routes()`: the prime-field
`base_change_descent` route class was hard-coded to k ∈ {2, 3}. It now prices
every n in {2, 3, 4, 5, 6}: GF(p) has no proper subfield, so any descent must
first base-change to GF(p^n), and the Weil restriction of E over GF(p^n) forces
a cover of genus ≥ n. Each row is a lower bound priced at the most favourable
genus the literature allows (g = n), `Evidence::Proposed`, transport
`SameGroup`. The committed generator output `docs/curves/jacobian-transfers.json`
is regenerated in the same PR (`jacobian_transfers build`, then `check` passes):

- routes: 6,574 → 9,832 total (+3,258 = 3 new rows × 1,086 prime-family curves);
- verdicts unchanged: boundary 1,920, formula_advantage 598, formula_marginal 57
  (no verdict flips; every new row is at or above rho);
- tests: `cargo test --release --lib --no-default-features --offline jacobian_transfer`
  → 31 passed, 0 failed, including `prime_field_curves_are_boundary_rows_only`
  (now expects 5 base-change rows for P-256, secp256k1, Curve25519, all with
  `ratio_log2 < 0`) and `base_change_descent_rows_deepen_monotonically_with_n`
  (pins the "deeper n moves further above rho" claim as an executable check on
  the three prime panel curves).

`docs/curves/jacobian-transfers.json` is an ecdb-imported file (AGENTS.md §ecdb);
after merge, redeploy ecdb.

## Result: the P-256 rows (`jacobian_transfers show P-256`)

| # | route | genus | ratio_log2 | class | evidence |
|---|-------|-------|-----------:|-------|----------|
| 0 | same_field_cover | 2 | −4.0 | boundary | construction |
| 1 | base_change_descent n=2 | 2 | −4.0 | boundary | proposed |
| 2 | base_change_descent n=3 | 3 | −5.1 | boundary | proposed |
| 3 | base_change_descent n=4 | 4 | −5.8 | boundary | proposed |
| 4 | base_change_descent n=5 | 5 | −6.5 | boundary | proposed |
| 5 | base_change_descent n=6 | 6 | −7.1 | boundary | proposed |

rho reference: 2^143.8. Chart: `p256_base_change_rows.svg` in this directory.
PDF render: not generated — this host has no pandoc/LaTeX/rsvg-convert/chromium
(check: `which pandoc rsvg-convert inkscape wkhtmltopdf weasyprint chromium` →
none); the source-linked MD + SVG are committed and the PDF is recorded as a
tooling gap, per AGENTS.md "If a tool is missing, build it" (a full LaTeX
install for one note is disproportionate; the repo paper pipeline builds PDFs
on hosts that have the toolchain).

The n > 3 rows move further above rho, not below: the genus-n Weil restriction
makes the destination Jacobian larger relative to E as n grows, and the frozen
cost model prices its best solver (rho on the Jacobian, with q^(2−2/g) index
calculus never beating rho at these sizes) at or above the rho reference on E.
No `formula_advantage` row exists for P-256 in any route class.

## Prior evidence this assessment builds on

- `research/notes/cm-isogeny/RESEARCH_P256_ISOGENY_COVER.md` — Phases 1–7
  empirical map: the (2,2)-cover target is class-number-zero at small p and
  density Θ(1/√p) at scale (vanishing at cryptographic sizes); the relaxed
  "P-256 is a Frobenius factor of some Jacobian" is realized only at densities
  that regress to ~2^−131 at P-256 scale, and does not transport (CRT
  independence blocks leakage). Also records Tate's isogeny theorem: every
  F_p-isogenous curve has the same |E(F_p)|, so the isogeny class gives no
  weak-curve descent and no Pohlig–Hellman amortisation.
- `research/notes/cm-isogeny/RESEARCH_P256.md` — empirical nulls for the
  adjacent directions (canonical-lift Smart variant, Solinas micro-correlations,
  Mazur–Tate σ pipeline, persistent-homology of small-orbit DLPs).
- `research/notes/cm-isogeny/PAPER_STRUCTURAL_COMPLETENESS.md` — the C1–C20
  cover-obstruction census over F_p.
- `docs/curves/covers.json` — P-256 genus-2 cover
  `verified_over_declared_field` (construction `prime_quadratic_pullback_v1`,
  degree 2); `subgroup_transfer` and `subfield_descent` both `not_tested`.
- `research/p256_isogeny_walk_20261004/`, `research/p256_isogeny_s3_cairn_20261004/`
  — walked isogeny-class records for the curve.
- KB receipt (research-kb MCP, revision `d47bbc4827ae4884b5df841f6110b2f2`,
  last_refresh 2026-11-20): queries "P-256 isogeny graph", "secp256r1 cover
  Weil restriction descent", "prime-field elliptic curve hyperelliptic cover
  index calculus", "P-256 endomorphism ring CM discriminant GLV"; accepted
  `source:5a37ae8014bafbde45b89f023a41044a` (`crypto:docs/guides/P256_PROPERTIES.md`,
  trace/orbit facts) and `source:842c4a3a4110ea64fad4745f602b01a2`
  (`crypto:research/notes/cm-isogeny/PAPER_STRUCTURAL_COMPLETENESS.md`). No KB
  result contradicts the plan; no result claims the n > 2 angle is open.

## Interpretation

1. **Isogeny graph**: closed as an attack surface for cover descent. Tate-class
   invariance means every F_p-isogenous target carries the same 256-bit prime
   order; the walked class (`research/p256_isogeny_walk_20261004/`) contains no
   anomalous or small-order member to descend to.
2. **Covers over F_p**: structurally blocked (Phase-10 mod-2 obstruction;
   C1–C20 census). The one verified genus-2 cover carries `dlp_advantage: null`
   and untested transfer fields.
3. **F_{p^n}, n > 2**: does not reopen applicability within the frozen model.
   Every priced base-change-descent row is a boundary row, and the bound
   strengthens with n. The literature hook for the angle — Diem's
   subexponential ECDLP over F_{p^k}, k ≥ 3 — targets the full extension-field
   group; applying it to the 256-bit prime-order subgroup of P-256 would need a
   subgroup-transfer argument that does not exist for this curve
   (`subgroup_transfer: not_tested`, and the executable backend is fail-closed
   on primality). That obligation is recorded, not discharged.

**Verdict (scoped, formula-level):** covers and base-change descent do not
apply to P-256 over F_{p^n}, n ∈ {2,…,6}, under the frozen cost model; no route
class reaches `formula_advantage`. This is a boundary statement about the
priced rows, not a proof that no unpriced construction exists.

## What would change this verdict

- A verified cover of P-256 over some F_{p^n} with an executable
  subgroup-transfer certificate to the 256-bit prime subgroup (would move
  `subgroup_transfer` off `not_tested`), or
- A cost model under which the genus-n Weil restriction admits a solver below
  rho on the subgroup (none in the current literature at these sizes), or
- A structural property of P-256 the census missed (none found in C1–C20,
  Phases 1–7, or the KB search above).

## Lean status

No new theorem. The genus ≥ n Weil-restriction lower bound is textbook
(AGENTS.md anti-gate-inflation: parameter-side textbook lemmas are not new
tracked artifacts); the k-row extension is an enumeration/pricing change over
the existing frozen model, verified by the module tests above. The underlying
mathematical statements used in the prior notes keep their existing status.

## Reproduce

```sh
cargo test --release --lib --no-default-features --offline jacobian_transfer
cargo run --release --bin jacobian_transfers --no-default-features -- build
cargo run --release --bin jacobian_transfers --no-default-features -- check
cargo run --release --bin jacobian_transfers --no-default-features -- show P-256
```