# EXP-AMO-L2B — native non-F4 solver for the L2 RR-divisor link system

Status: **frozen 2026-12-15 before any implementation or measurement run.**
All predictions and thresholds are `[pcc:unverified]`. Follow-up to the
frozen L2 protocol (EXP-AMO-L2-PROTOCOL.md) and the measured clean negative
recorded in its 2026-12-15 run record (charged cost 104–112x the better
native arm, 99.8% of C_L2 the F4 row-reduction stage; lead stopped under the
predeclared kill rule). Owner request 2026-12-15, recursive goal chain after
merged PR #8311.

## Question

The L2 Riemann–Roch divisor formulation is verified exact (whole-V parity
9/9, per-part parity 9/9) but loses on cost because its solver stage is F4.
Question: can the same link system be decided **natively** — without F4 — at
a charged cost below the audit-corrected raw-support break-even?

## Mechanism (frozen)

The four link equations in (x₀..x₃, α, σ, τ), with e₁..e₄ the elementary
symmetric functions of the abscissae (from the frozen L2 protocol):

```
eq1: e₁α² + 2ασ − 1 = 0
eq2: e₂α² − σ² − 2ατ = 0
eq3: e₃α² + 2στ − a = 0
eq4: e₄α² − τ² + b = 0
```

eq1 forces α ≠ 0 (at α = 0 it reads −1 = 0; the L2 decoder already records
the α = 0 chart as absent by construction). Given a candidate abscissa
4-tuple, e₁..e₄ are determined in F_p and the system is 4 equations in the
3 unknowns (α, σ, τ):

1. From eq1: 2ασ = 1 − e₁α²  (σ = A/(2α), A = 1 − e₁α²).
2. From eq2: 2ατ = e₂α² − σ²  (τ = B/(2α), B = e₂α² − σ²).
3. Substitute σ, τ into eq3 and eq4 and clear denominators **fraction-free**
   (multiply through by powers of α, never divide): two univariate
   polynomials P₃(α), P₄(α) in F_p with deg P₃ ≤ 6, deg P₄ ≤ 8. The
   implementation derives them by symbolic substitution on the cleared
   equations — the hand-derived closed forms are NOT hardcoded; a unit test
   cross-checks the derived coefficients on a known zero-sum quadruple.
4. Candidate α values: roots of gcd(P₃, P₄) over F_p via a fraction-free
   pseudo-remainder sequence (the prime31 lane's `prem` precedent: repeated
   fraction-free pseudo-division preserves the gcd up to units over a field).
   Root-finding uses the repository's native finder
   (`prime_fast::find_roots_fp64_cz`, Cantor–Zassenhaus with degree-≤3
   shortcuts); α = 0 candidates are discarded (step 0).
5. Back-substitute σ = A/(2α), τ = B/(2α); verify all four link equations
   numerically; then reuse the existing `decode_root` verification path
   (affine zero-sum and [d]G = Q) so the accepted-tuple semantics are
   identical to the F4 path.

Boundary handling (recorded per cell, never silently dropped): α = 0 never
occurs; repeated abscissae classify as `RepeatedRoot`; P₃ ≡ 0 (eq3 degenerate
after elimination) → candidates are the roots of P₄ alone; P₄ ≡ 0 → roots of
P₃ alone; both ≡ 0 → the subset is degenerate-compatible, decided by
`decode_root`; PRS early termination with a zero remainder → gcd is the last
nonzero remainder. Every candidate root still passes `decode_root`; the
parity gate compares **verified tuples only**, so boundary-class counts may
differ between the F4 and native paths and are recorded, not compared.

## Scope and enumeration

Domain constraints are replaced by enumeration: whole-V enumerates all
C(s,4) abscissa 4-subsets of the base V; per-part enumerates the
(s/4)⁴ one-point-per-part tuples (the Split4/Expanded4 scope). No domain
equations, no F4, no vanishing ideal.

## Fixtures and seeds

- **Development cells (P_toy):** T101, T211, T1009 × seeds 0,1,2 (the frozen
  manifest; base size 16).
- **Holdout cell (H16), frozen now, before any run:** p = 1021, a = 1, b = 6,
  r = 991 (prime, cofactor 1, #E = r verified by full Legendre enumeration),
  G = (2, 1017) with [r]G = O verified, Q = [5]G = (579, 508) with [r]Q = O
  verified, 4a³ + 27b² = 976 ≠ 0 (nonsingular). Seeds 0,1,2; base size 16;
  base-selection streams are the manifest's generic construction at fixture
  id "H16" (a manifest extension in the spirit of #8319 D4 — recorded, the
  construction is domain-separated by fixture id).
- **Ladder rungs (cost measurement):** T16, T20, P24a × seeds 0,1,2 with the
  frozen base sizes; whole-V parity against the exhaustive oracle is also run
  at the rungs (the oracle is cheap at these sizes) so exactness is checked
  where cost is measured.

## Acceptance and decision rules (frozen)

- **Exactness (required for any positive result):** on every P_toy cell, the
  holdout cell, and every ladder rung, the whole-V verified-tuple set equals
  the exhaustive affine oracle set, and the per-part verified set equals the
  Split4-verified and Expanded4-verified sets. A mismatch is an
  implementation defect and a negative for that implementation.
- **Cost (the positive gate):** per cell, the native solver's complete
  charged cost C_native (ledger field + group ops plus root-finder field
  multiplications, base generation shared and not double-charged) must
  satisfy the audit-corrected raw-support break-even

      C_native < C_Split4 · N_whole / N_part

  where N_whole and N_part are the whole-V and per-part verified support
  counts of the same cell (the T101 rep0 ceiling this formula gives on the
  recorded F4 numbers is 27,021,002; every cell gets its own ceiling from
  its own measured counts). The looser "within ~1.5x Split4 per relation"
  screen is NOT accepted (it would still be a 50% per-relation loss).
- **Positive gate:** exactness on all cells including the holdout, the cost
  gate on all cells, and exact scalar replay of every recovered relation
  (the existing replay subcommand). No exponent claim follows from toy cells.
- **Negative/inconclusive:** cost gate failed on any cell → record the ratio
  per cell; a timeout/cap is inconclusive, not a negative; no tuning of
  seeds, degree bounds or budgets after seeing outcomes.

## Charged ledger

Charge: e₁..e₄ evaluation; P₃/P₄ construction; every PRS pseudo-division
step (field ops); root-finding (gcds and square roots); back-substitution
and link-equation verification; all `decode_root` group work and the [d]G=Q
checks; enumeration overhead. Record per cell: subsets enumerated, candidates
accepted/rejected by class, PRS steps, root-finder field multiplications,
peak RSS where measured. Wall time only as a contended diagnostic.

## Sources checked (KB + repo)

- KB receipt: `kb_status` revision d47bbc48, last refresh 2026-11-20 —
  **stale** for this work and lexical-only (hybrid_current = false); fallback
  noted. Queries run: "pseudo-division polynomial remainder sequence solve
  small system F_p without Groebner"; "Riemann-Roch divisor Amadori prime
  field elliptic curve discrete log"; "univariate polynomial root finding F_p
  gcd X^p - X subresultant"; "split graph factor base relation collection
  prime field". Top hits: `source:066837e5` (extension-field decomposition /
  Weil-restriction note) and `source:3521256f` (IC boundary ledger) — adjacent
  mechanisms, not this exact elimination; no direct prior art found for a
  fraction-free elimination of these link equations. A miss is not absence.
- Repo research: `research/prime31_ic_20261115/native/PRIME31_FROBENIUS_PSEUDO
  GCD_BATCH_PROTOCOL_20261118.md` (fraction-free `prem` precedent,
  Prime31-Frobenius-specific); `research/prime31_ic_20261115/rr9/HORNER_*`
  (Horner elimination of the Prime31 14-variable chart);
  `research/prime_split_graph_triangular_20261210/` (shared triangular
  extraction — rejected its own proposed advantage);
  `research/prime_gag_split_graph_protocol_20261211/` (presentation planning).
  **Correction:** the SCALE_SYNTHESIS draft's candidate name "qq-horner
  pseudogcd machinery" matches no file in this repo or the goals tree; the
  actual machinery is the fraction-free pseudo-division precedent above plus
  the repo's native root-finder.

## Non-claims

No sub-rho, exponent, security, leaderboard, benchmark or PCC claim. The
break-even gate is a cost screen, not an asymptotic statement. This protocol
needs its own admission; it does not reopen the stopped L2 formulation — the
F4 L2 numbers stay as recorded.