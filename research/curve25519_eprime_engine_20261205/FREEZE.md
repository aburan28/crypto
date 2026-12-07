# Freeze record

- Protocol: `PROTOCOL.md` as of the commit that adds this file (the freeze commit; its hash is written to
  `run.log` by the launch line and into README.md after the run).
- Instrument: `target/release/curve25519_family` built from this branch at engine commit 2de7c113d3
  (`src/bin/curve25519_family.rs`: explicit short-Weierstrass input and `twoisog`), release profile,
  sha256 `a7d8ee6a3c83983f5d25a225447c756a6c538c792f87683aca174a11f66aead4`.
- Instrument control (P7): `control_check.json` (target sequences of three recorded cells exact;
  field_ops unit ratios 3.336, 2.663, 3.336 recorded as a disclosure).
- Smoke: `smoke/` (role-8 seeds), labelled "smoke, not data"; it ran before this freeze.
- Frozen files: PROTOCOL.md, run_cells.py, analyse.py, control_check.py, l3_baselines.json; sha256 in
  `FREEZE.sha256`.
