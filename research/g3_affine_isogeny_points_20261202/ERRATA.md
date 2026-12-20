# ERRATA

## E1 (2026-12-02): the `checks` block of `data/verify_p47.json` was edited after the run

Found by the independent validator (finding F1 in `validation/P1_REPLAY.md`).

**What happened.** The pure-Python P1 run (`src/verify_p47.py`, 285.63 s) wrote
`reports/run_p47.log` and `data/verify_p47.json`. Its check
`Lpoly_matches_P_J` compared the producer's L-polynomial, listed
`T^0..T^6`, with the lab's published `P_J`, listed in the reverse order, so
it printed `false`. That is what the log records. After the run, in the same
session, the producer edited the JSON by hand: it set
`checks.Lpoly_matches_P_J` to `true` (comparing in either order) and added
`checks._Lpoly_note`. It also changed the comparison in `src/verify_p47.py`
to accept either order. The run was not repeated, so the committed log and
JSON disagree on this one flag at the same wall time.

**What is affected.** Only that flag's provenance. No count, L-key, group
order or other value in either file changed, and the polynomial itself was
right in both listings: the validator's independent native replay
(`validation/P1_REPLAY.md`, verdict REPRODUCED, 50/50 checks, rerun by the
producer with the same result) confirms that the characteristic polynomial
equals the published `P_J`.

**What was not done.** `data/verify_p47.json` and `reports/run_p47.log` are
left byte-equal: the replay report pins the JSON's SHA-256
(`b6f00b709b8a4536f48bad76487e15f42d1098f87be2cbc36f8c7f338cc7bcd7`). The
native replay is the record of reference for P1; the Python run is kept as
historical evidence.

**Rule for next time.** A run's output files are edited only by rerunning the
run, never by hand; a correction to a recorded file goes into this file.

## E2 (2026-12-03): citations in THEORY.md and COVERAGE.md corrected

Found by the literature check (`LITERATURE_CHECK.md`, `[pcc:unverified]`). (a) The exponent
`2 - 2/(d-2)` and exponent 1 for plane quartics are in Diem, JTNB 2013, proven under a
totally-split-line hypothesis, not in Diem 2006, which proves `q^{4/3}` at genus 3. (b) The 18.6%
figure for Smith's route is a heuristic expectation under Smith's Hypotheses 1-4, not a density for
prime-order curves. (c) For finite fields the `chi_18` criterion is Ritzenthaler, arXiv 0901.2920,
Prop 2.3; Lachaud-Ritzenthaler-Zykin states it over subfields of C. (d) The complementary-success
statement sits in the paragraph after Smith's Remark 4. No computed value changed. The
pinned Lean files and claim `PCC-20261202-e9c501` are unaffected.

## E3 (2026-12-04): corrections after the red-team review

`RED_TEAM.md` (20 findings: 3 blocking, 10 important, 7 minor; a challenge, not a ruling; `[pcc:unverified]`). Corrections
applied in this change, by finding:

- **R1 scope.** The 75.8% and 0.736 figures hold for irreducible-septic prime-order curves only (about two thirds of prime-order
  curves). Stated at the top of `README.md`, `COVERAGE.md`, `REPORT_CHI18.md`, `THEORY.md`.
- **R2 comparison.** The "lift from 18.6% to 75.8%" compared a heuristic expectation for random curves (Smith) with a measured
  fraction on a different population. Withdrawn.
- **R3 title.** "constructive 75.8% transfer" retracted; the README is retitled. Nothing constructive was delivered.
- **R10.** Lean `counts_agree` is a tautology; the header comment of `P1Arithmetic.lean` (comment only, no theorem changed) and
  `RECEIPT_P1ARITHMETIC.md` say so. It is not evidence that the two curves share `N_2, N_3`.
- **R15.** Both-twisted is 252/1000 = 25.2%; no usable kernel is 264/1000 = 26.4%. "About 26%" meant the latter.
- **R17.** Missing `[pcc:unverified]` tags added in `THEORY.md` and `PROTOCOL.md`.
- **R4, R5, R7, R9, R11 to R14, R16, R18 to R20.** Not edited in place; each stands as stated in `RED_TEAM.md` and is
  carried by the scope block above. In particular: the census decision rule has no power against fair-coin labels (R4); the
  label constant `kappa_p` was measured, not only fitted, on eight primes, and has since been tested up to p = 97 by the
  native Smith control (`FOLLOWUPS.md`) (R5); the census labels at 53 to 97 have no independent replay (R7); Lean theorem
  `hK` on the census instance is vacuous for odd-order rational points (R9); `P_X = P_J` is necessary, not sufficient, for
  the target to be the quotient (R11); the exponent sentence mixes an asymptotic exponent with a toy sample and omits
  the cost of the isogeny on points (R12); the persistence test was stated for p about 10^3 to 10^4 and run at 53 to 97 (R13).
- The pinned `lean/PROOF_MAP.md` and `lean/RECEIPT.md` still say "no pcc claim binds"; claim `PCC-20261202-e9c501` now
  binds them (R16). They stay byte-equal because the claim pins them; this entry is the correction.

## E4 (2026-12-05): the label-invariance-in-t observation was overstated

Found by the NC-U analysis (`validation/sl-replay/NC_U_ANALYSIS.md`, `[pcc:unverified]`). (a) The statement in `validation/sl-replay/REPORT.md` and in the session summary that the label is unchanged under `t -> t+1` on 2172/2172 non-zero kernels, and so is not noise, is withdrawn as evidence for the labels: the invariance follows from the exact identity `val(t') = val(t) * (f(t')/f(t))^(-27)` (weight 27 derived from the formula, no violation in 155,654 kernel/t' pairs), so it holds for any evaluator that is Moebius covariant, including one whose labels are wrong or noise. (b) The "about 29 expected" coincidence figure used a wrong null; the exact independent-uniform expectation is 31.87, and the observed 75 equals the structural expectation 75.53 once the small-subgroup effect (3 | p-1) of the identity is counted. The replay's own result (0 mismatches on 2200/2200 census kernels) is unchanged. The census labels still lack per-kernel ground truth above p = 47 until the quartic codomain check reports.

## E5 (2026-12-05): the label function now has per-kernel ground truth at p = 53 to 97 on a sample

Not a correction but a status change for E4 (a) and red-team R4. `validation/quartic-codomain/REPORT.md` (`[pcc:unverified]`): an explicit plane-quartic point count (codomain order only; no isogeny on points) matches the census label on 600 of 600 sampled kernels, 30 per prime per label at ten primes, 517 curves: label jac gives `P_X = P_J` (300 of 300), label twist gives `P_X = P_J(-T)` (300 of 300). The label function is therefore not noise on that sample, which the t-invariance check could not show. Limits: lab-common specification (theta tables, sigma, kernel S = 001000), the 1400 unsampled and 27 degenerate kernels, curves outside the irreducible-septic population, and `P_X = P_J` being necessary but not sufficient for the intended quotient (R11). The crate lives at the repository root `validation/quartic-codomain/` (not under this directory) because its scripts and provenance reference that path.

## E6 (2026-12-16): the quartic codomain check now covers every non-degenerate census kernel

Extends E5. `validation/quartic-codomain/REPORT_FULL.md` (`[pcc:unverified]`): the explicit plane-quartic point count (codomain order only; no isogeny on points) matches the census label on 1973 of 1973 non-degenerate kernels (977 jac give `P_X = P_J`, 996 twist give `P_X = P_J(-T)`), 1000 curves, ten primes 53 to 97; the 1373 kernels outside the earlier sample pass 1373 of 1373; the 600 earlier kernels replicate byte for byte. At the five primes with p = 3 mod 4, 989 of 989 pass, so the `kappa_p = chi_p(-1)` convention is supported there; it is not derived. The 27 degenerate kernels (`val = 0`) all return the builder status "vanishing even theta (hyperelliptic codomain)" and no quartic is built; this is recorded, not graded. Limits unchanged from E5: lab-common specification, `P_X = P_J` necessary but not sufficient for the intended quotient (R11), N3 from one implementation, curves outside the irreducible-septic prime-order population, primes above 97.
