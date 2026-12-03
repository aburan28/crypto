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
