# Development evidence manifest

- **Schema:** `prime-lead-development-evidence/v1`
- **Status:** development controls only; no EKS experiment outcome. `[pcc:unverified]`
- **Source:** `630c0f9fe5c4ffea917469a52d0608c7a3aac529`
- **Host:** local Linux x86-64 development container; no isolation level and no wall-time result.
- **msolve:** version 0.11.0, source `3672113ee2c696a2ac9c637636e0f7214f500ba1`.

## Commands

```sh
CARGO_TARGET_DIR=target-prime-lead-execution RUSTFLAGS='-C target-cpu=x86-64' \
  cargo +1.99.1 build --locked --release --no-default-features \
  --target x86_64-unknown-linux-musl \
  --example prime_lead_gag --example prime_lead_section \
  --example prime_lead_pkm --example prime_lead_transport

target-prime-lead-execution/x86_64-unknown-linux-musl/release/examples/prime_lead_section \
  development/section-small.json
target-prime-lead-execution/x86_64-unknown-linux-musl/release/examples/prime_lead_transport \
  development/transport.json
target-prime-lead-execution/x86_64-unknown-linux-musl/release/examples/prime_lead_pkm \
  development/pkm.json
PATH=/tmp/opencode/msolve-build:$PATH \
  target-prime-lead-execution/x86_64-unknown-linux-musl/release/examples/prime_lead_gag \
  selftest development/gag-selftest
cargo run --example prime_lead_gag -- preflight development/gag-preflight
cargo run --example prime_lead_section -- --s59 \
  research/prime_field_new_leads_execution_20261210/derived-seeds.jsonl \
  development/section-s59-smoke.json 1
cargo run --example identity_certificate_prime_lead_section > identity-certificate.json
cargo run --example prime_lead_visual
```

The actual output directories used for the GAG JSON were temporary; the compact
reports were copied unchanged into this directory. `DEVELOPMENT.md`,
`development.svg` and `development-report.typ` are generated only from these
records. `development.pdf` was rendered with Typst and inspected as a one-page
PNG render after removing duplicate labels. No canonical graph was changed:
there is no qualified new IC/rho measurement to display.

## Files

- `section-small.json`: exhaustive F5 selected/uniform controls.
- `section-s59-smoke.json`: one development case on each S59 fixture.
- `transport.json`: exact map, row, rank and negative controls.
- `pkm.json`: special-j quotient, duplicate-row and vacuity controls.
- `gag-selftest.json`: 11 sign-complete solver selftest reports.
- `gag-preflight.json`: all 16 frozen no-solver fixture reports.
- `DEVELOPMENT.md`, `development.svg`, `development-report.typ`,
  `development.pdf`: the descriptive report and its visual.

No EKS request was submitted. The full GAG `run` and S59 `--s59` commands without
a case limit remain unexecuted.
