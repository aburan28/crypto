# Identity issue and replay custody

Issued 2026-12-04 03:48 UTC, after the paired m5 panel's post-call custody
check. The frozen identity source was committed at `c7d1684f74`. The
shared branch HEAD at evidence collection was `0ec5143425fc3bb8ae4af670dce719d5cae27164`.
No identity source file changed between build, issue, and replay.

From the repository root, all commands returned exit code 0:

```sh
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  PATH=/workspace/.cargo/bin:$PATH CARGO_TARGET_DIR=/workspace/.cargo-target \
  cargo build --release --locked --offline \
  --manifest-path research/m61_dickson_m5_20261204/identity/Cargo.toml
/workspace/.cargo-target/release/m61-dickson-m5-identity issue \
  research/m61_dickson_m5_20261204/identity/evidence
/workspace/.cargo-target/release/m61-dickson-m5-identity verify \
  research/m61_dickson_m5_20261204/identity/evidence
/workspace/.cargo-target/release/independent_check \
  research/m61_dickson_m5_20261204/identity/evidence
```

The last build's stdout/stderr and each program's stdout/stderr are
retained here. The issuer accepted the two exact statements and rejected
one +1 mutation at its first evaluation point. The independent checker
accepted both records, rejected a digest mutation, and checked fixed
on-curve, off-curve, and double-root examples. Each record has `proof: null`.

| Object | SHA-256 |
| --- | --- |
| `src/main.rs` | `89adc96c5411ad07c7f5e592ff0190abb1086af0bef8debc3fa7582858dfa4b9` |
| `src/bin/independent_check.rs` | `3e9e2533fa16c0e1e103027de2feff41d3bd8e7bedb6ea94ff64a899ca8dfe32` |
| `Cargo.lock` | `fec146093a1b10cebb4862ebe348a48073a834287628e04125d6b091227b83c3` |
| issuer binary | `4a805063d45a5c56ce0fe3aed929443cc44427db969616fef885667ec8f8dd58` |
| independent checker binary | `f0ab9a12b6f84c50a4023e35547251541cc55f6480f2965066250175e0d5a2e9` |
| `quintic-division.identity.certificate.json` | `17f83f64a1f62b4ae13d1facda93fa3acc7aa7234de78f00e19e7446e8086535` |
| `repeated-specialization.identity.certificate.json` | `1887721383ba60f8d775e0c261388d9a9b591600ef4ed13b565ab110c08e7392` |
| `issue.stdout` | `d3ac1e64ebf954bba4f96677179fcc79efffb2ee8f5c531a3e2d06cecd02c53d` |
| `verify.stdout` | `e8dbe2876042f087a103969658a645a33d418b22afbd5eae9e14741a37bb0fa8` |
| `independent.stdout` | `b42f1d268d4e307ea09773a4031b46100eef7658b3dcf0e732da8de9c672fe71` |

`build.stdout`, `issue.stderr`, `verify.stderr`, and `independent.stderr`
are empty. `build.stderr` contains Cargo's successful release finish line
and unrelated dependency dead-code warnings; its SHA-256 is
`daf1356264bbff2212b43ebd3a5fe4bb25bea564aaeb6d1a10fbda7cc705ac43`.
