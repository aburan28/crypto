# Frozen historical source snapshots

These Python files and the benchmark manifest are preserved verbatim as evidence of the historical wave-3 experiments. They are **not** a new Python research implementation or a supported native harness. The repository's implementation-language rule requires a native replacement before extending the work or making a new performance claim.

- `exp_b11_*.py`: RCB reference formulas, QF_BV encoders, CNF encoders, and wall harnesses.
- `exp_b12_*.py`: LadderPrime reference/census and QF_BV/CNF encoders.
- `exp_b13_fp3.py`: Montgomery-over-F_{p^3} reference and QF_BV comparison.
- `bcommon.py`, `ecdlp_cnf.py`: historical shared field/reference and Tseitin primitives used by those snapshots.
- `bench/manifest.json`: frozen D-bench instance parameters.

The commands that produced the historical receipts are recorded in `../REPORT.md`. CaDiCaL extraction requires `--modelalllits=true`; the x-only gate accepts both sign branches, while the full-point gate accepts only the exact target.

Source and manifest hashes are pinned in `../SHA256SUMS`. Detailed historical pursuit reports are preserved byte-for-byte through `../historical/.artifacts.json`.
