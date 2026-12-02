# New leads worth trying, ranked (2026-12-02)

**Kind.** desk note; no run. **Sources.** The workspace IC thesaurus (2026-11-18),
`binary-koblitz.md` §B, `transfers-covers.md` §B, `engines-measurement.md` §B, and the records they
cite; the cards in `crypto:backlog/`. This note picks the leads those sections leave open that the
2026-11-30 survey and the 2026-12-01/02 work did not already cover, and says for each what the
first action is, what it costs, and what blocks it.

## Ranked list

| # | lead | what would move | first action | cost | blocker |
|--:|:--|:--|:--|:--|:--|
| 1 | **MutantXL closure at m = 4, ℓ ≥ 7** (binary §B1; engines #4) | the only measurement that can move the ECC2K-130 m = 4 row (2^68.43 at D = 4 vs 2^71.13 at D = 5) | closure on paired unsat draws at m = 4, ℓ = 7 with `pe_closure` | the ℓ = 7 step is the unexplained one; the (3,(19,7)) cell needed ≥200 GB, so a memory plan comes first | large host (the m = 4 cell may fit less; unmeasured) |
| 2 | **P_{φ,n}/Q_{φ,n} at n = 5** (this session's FHJRV thread) | reproduces the paper's last two rows (182 and 32 terms) natively, and validates the G2/G4 invariant maps as tools | construct `P_{φ,5}` = numerator of `S_5(φ^{-1})`, express in `(s_1..s_4, e_5)` by collocation, count; same for Q in `(σ_1..σ_3, w_0, w_1)` | hours of coding + one linear solve (candidate space ~10^3; release build recommended) | the invariant maps for G2/G4 are not implemented; n = 3, 4 are checked against the paper's explicit formulas |
| 3 | **SGGM δ-census bin** (structure §B1, T23) | a run-free kill test for every IC row; the spec is landed | extend `lit2026_w3_ggm_audit.rs` into `sggm_census` with the session arms and the `--check` regression against `table.json` | ~1 day; read-only | none beyond implementation; the definition is settled (δ is a fraction) |
| 4 | **T18 rank-indexed `f4_gf2` engine + 24-var switch A/B** (engines #1, #9) | 5.6× kernel / ≈10× call-path with bit-identical rows, never wired; also a possible 2× regression in the default ≥24-var switch | add `SolverEngine::RankIndexed`; frozen A/B at 22–32 variables with the A/A control (`f4_ab_confirm` exists) | ~1 h per A/B once wired; wiring is the work | `f4_gf2` is not referenced from `mod.rs` in this checkout; confirm the module state first |
| 5 | **Non-pair (2,2,2) / odd-ℓ (ℓ,ℓ,ℓ) kernels for prime-order genus-3** (transfers #6) | the only remaining way to reopen Smith/Tian for prime-order genus-3 Jacobians | re-freeze the L06 gate; compute one non-pair isogeny codomain | desk + medium compute | no construction yet; the L06 gate must be re-frozen |
| 6 | **T24 fall-space predictor** (engines #5, binary #6) | the only instrument that could choose which big-memory cells to buy | freeze the model and score it on the 148 recorded draws + (4,6) | ~1 day, no new runs | the model file exists only as a report section; data plumbing in Rust |
| 7 | **T19/T22 equivariant F4 at d > 40** (engines #2, binary #4) | 95× fewer row ops at n = 11; the cap excludes n = 131 | lift the cap with `WideGf2x3`; measure the F_{2^130} mul-add at d words (kill test) | days of engineering | `equivariant_f4.rs` cap and the missing hyperoctahedral flips |

## Why these and not the others

[pcc:unverified] - The four tracks already run (special-j, cuso, full counts, the thesaurus's three big leads) are
  not repeated here; this list is the residue after them.
- Lead 1 is first because it is the *only* remaining measurement with a plausible exponent effect
  on the reference family (ECC2K-130 m = 4), and because the closure instrument exists
  (`partial_enlargement.rs`). Its blocker is memory, not method.
- Lead 2 is second because it is the direct continuation of the FHJRV reconciliation: the n = 3, 4
  counts are verified, so the invariant maps are well-posed; n = 5 is a coding task, not a research
  question.
- Lead 3 is third because the specification is already written and the kill test is cheap; it is
  engineering, not an exponent lead.
- Leads 4–7 are real but costlier or less likely to move an exponent; they stay on the list with
  their thesaurus references.

## What the list deliberately leaves out

Anything the thesaurus marks CLOSED (enumerate/table/k-sum, m = 2/3, Coppersmith for S₃–S₅,
residual partial relations, retained-setup online wins, Hecke/Heegner, EDS/nets, torsion bases on
prime order, extension-field embedding, hashed tensor, x-line special-j, self-pairing, etc.) is
not a lead here. A "new lead" that reopens one of those needs new evidence, not a new framing.
