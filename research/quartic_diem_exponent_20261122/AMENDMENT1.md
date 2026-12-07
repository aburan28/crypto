# Amendment 1 (2026-12-05, before any analysis of p1.jsonl and before P3)

1. P2 (q = 262147) was killed on 2026-11-22 18:11 UTC (`p2_abort_note.txt`), invoking PROTOCOL section 3's fallback. The grid is
   q = 4099 ... 131101 (6 values, 32x). Because 262147 is absent, the analysis window **all** (4099 ... 131101) is the primary
   window; **main** (8209 ... 131101, 5 values) spans 15.97x and is reported as secondary. The R13-A claim over 262147 is NOT tested.
   Predictions Q1-Q4 are kept; Q3's "<= 0.004 at 262147" cannot be evaluated and is reported at 131101 instead (no verdict on the
   original sentence). The expected-rho model (which would serve 262147) is then used only for the keys without a measured rho run.
2. P1 was interrupted by a host reset during the q = 131101 runs (no `done` line; process gone when the session resumed 2026-12-05).
   Finished at 131101: all four arms for 5 of 6 (instance, seed) pairs (missing: curve 177, seed 2), and the rho arm for 2 of them
   (curve 53 seed 2, curve 89 seed 1). Nothing was rerun at 131101: the binary cannot select instances and the search alone is
   about 3 h. 131101 therefore has 5 runs (3 curves), rho measured on 2 and EXPECTED (protocol section 1 item 2 model) on 3.
   `analyze.py` handles this unchanged (rho = measured where run, expected otherwise; per-key arm rows). The rho measured/expected
   labelling is per q in the tables.
3. P3 (clean wall rerun) is run now as frozen. Files `p1.jsonl` are used as written (172 quartic-block run rows).
