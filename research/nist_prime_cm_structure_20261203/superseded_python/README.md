# Superseded first pass (Python / cypari2) - not evidence

The first pass of this study (commit `f881302aa8`) drove PARI 2.19.1 through the
`cypari2` Python bindings and re-verified with a pure-Python checker. `crypto`
AGENTS.md ("Implementation language: no Python") does not allow Python for research
computation or certificate verification, so the execution path was replaced the same
day by native code: PARI/GP scripts in `../gp/` (gp 2.15.4) and the Rust tool in
`../native/`. Every result cited in `../REPORT.md` comes from the native path.

These files are kept unchanged so the provenance is visible. They carry no conclusion.

- `*.py`: the first-pass scripts.
- `logs/`: their run logs. The P-192 class group (`classgroup_P-192.jsonl`, 227 s under
  PARI 2.19.1, GRH) is recomputed natively by `../gp/classgroup.gp`
  (`../logs/gp_classgroup_P-192.jsonl`); the P-224 and P-256 class-group runs were stopped
  at port time and restarted under gp. `../REPORT.md` §3.4 names the source of every exact
  class group it prints, and uses this file only while the native run has not finished.
- `outputs/cm_structure.cypari2.json`, `outputs/embedding.cypari2.json`: first-pass
  outputs. Cross-version check (2026-12-03): D_K, f_pi, f_E, the Redei 4-rank, the
  minimal endomorphism norm, all 24 Lenstra invariants and the twist invariant agree
  exactly with the native gp 2.15.4 outputs for all five curves, and the embedding
  degrees agree.
- `outputs/factor_hints.json`: superseded by `../gp/factor_hints.gp`.
