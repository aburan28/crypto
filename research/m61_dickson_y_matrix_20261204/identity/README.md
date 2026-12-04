# Finite-field guard identity records

This directory records two polynomial identities used by the y-chart
supplied-section guard. Its issuer uses the repository's
`identity.certificate/v1` API over `Fp`, `p=2^61−1`. The separate
`independent_check` binary replays each certificate with another checker
seed and evaluates its expression tree at 128 points with its own field
arithmetic and point stream. It also checks fixed planted, duplicate and
zero-ordinate examples over `F_8191` and `F_31`. A one-term mutation must
be rejected during issuance.

The two statements are:

1. With `c=s(r+v)−a r²−b r`, the section value
   `a v²−b v+c=(r+v)[s−b+a(v−r)]` (syntactic degree 3).
2. For `H(Y)=∏(Y−y_i)=Y⁴+h3 Y³+h2 Y²+h1 Y+h0`, the opposite-root
   guard `h1²−h1 h2 h3+h0 h3²=−∏_{i<j}(y_i+y_j)` (degree 6).

Generate and replay from the repository root, using a source-frozen
commit and an initially empty `identity/evidence` directory:

```sh
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  CARGO_TARGET_DIR=/workspace/.cargo-target \
  /workspace/.cargo/bin/cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_y_matrix_20261204/identity/Cargo.toml \
  --bin m61-dickson-y-identity -- issue \
  research/m61_dickson_y_matrix_20261204/identity/evidence
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  CARGO_TARGET_DIR=/workspace/.cargo-target \
  /workspace/.cargo/bin/cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_y_matrix_20261204/identity/Cargo.toml \
  --bin m61-dickson-y-identity -- verify \
  research/m61_dickson_y_matrix_20261204/identity/evidence
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  CARGO_TARGET_DIR=/workspace/.cargo-target \
  /workspace/.cargo/bin/cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_y_matrix_20261204/identity/Cargo.toml \
  --bin independent_check -- \
  research/m61_dickson_y_matrix_20261204/identity/evidence
```

Both records have `proof: null`: finite-field evaluation and extra-point
replay do not provide a universal formal proof. The conditional claim
that `U=V=0` plus the bilinear inequality yields four distinct rational
base points rests on the written argument in `PROTOCOL.md` and separate
point/section/group-law replay; these polynomial certificates alone do
not certify a relation finder or any ECDLP complexity bound.

Source commits before issuance: `73a4a8b6e0` (issuer, independent
checker and locked dependencies) and `7f1a04bb18` (separate checker
digest-mutation refusal). The issuer seed is `0x202612046731` with 32
points; its extra-point seed is `0x20261204D1C56731` with 64 points.
The separate checker uses seed `0x1D3A202612046731` for 80 library
extra points and `0xB19B202612046731` for 128 direct points. The
issuer and separate checker source SHA-256 digests are, respectively,
`5e0a633ca2f13149d48d39cd61d96e94c57d9cba05f8ae5f972a6c6681540fff`
and `a4d119b0ef4b79269e8f830dc971db8b350b4203a6be757a5a90df2d242e613f`.

The first queued issuer invocation was cancelled with exit 130 while
waiting for the shared Cargo build lock, before its binary ran or any
certificate was emitted. Its stdout, stderr and reason are retained in
`evidence/issue-queued-cancelled.*`; issuance resumes after the capped
coordinate panel to avoid timing contention.
