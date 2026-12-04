# Finite quintic-section identity records

This directory issues two `identity.certificate/v1` records over
`Fp`, `p=2^61−1`. Both certify **unconditional polynomial divisions with an
explicit curve-equation remainder**. Let `f(x)=x³−3x+40`,
`A=x³+b x²+c x+d`, `d=s(ur+v)−r³−br²−cr`,
`W=A²−f(x)(ux+v)²`, and let `Q5` be the monic synthetic quotient
of `W` by `x−r`. The first statement is

`W(x)=(x−r)Q5(x)+(s²−f(r))(ur+v)²`.

For the second, set `gamma=s−r²`, `(b,c,u,v)=(w,gamma,1,w)`,
`A=(x+w)(x²+gamma)`, and let `C3` be the monic cubic synthetic
quotient of `(x²+gamma)²−f(x)` by `x−r`. The statement is

`W_spec(x)=(x−r)(x+w)² C3(x)+(x+w)²(s²−f(r))`.

For a target on E40, `s²=f(r)` makes the remainder zero. The
repeated-root specialization used in the expanded-output argument is
then valid. Neither certificate assumes the curve equation, proves an
all-`B` support bound, finds a section, certifies a coordinate miss, or
prices an ECDLP algorithm. Both records have `proof: null`.

The issuer evaluates each statement at 32 deterministic points and the
repository checker replays 64 extra points. A separate Rust checker
replays another 80 checker points and compares each expression tree
with direct coefficient-array arithmetic at 128 independently generated
points. Its fixed controls cover an on-curve quintic, an off-curve
remainder, and an on-curve doubled root. The issuer refuses a +1
identity mutation; the separate checker refuses a changed digest.

After source freeze, from the repository root:

```sh
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  CARGO_TARGET_DIR=/workspace/.cargo-target \
  /workspace/.cargo/bin/cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_m5_20261204/identity/Cargo.toml \
  --bin m61-dickson-m5-identity -- issue \
  research/m61_dickson_m5_20261204/identity/evidence
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  CARGO_TARGET_DIR=/workspace/.cargo-target \
  /workspace/.cargo/bin/cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_m5_20261204/identity/Cargo.toml \
  --bin m61-dickson-m5-identity -- verify \
  research/m61_dickson_m5_20261204/identity/evidence
RUSTUP_HOME=/workspace/.rustup CARGO_HOME=/workspace/.cargo \
  CARGO_TARGET_DIR=/workspace/.cargo-target \
  /workspace/.cargo/bin/cargo run --release --locked --offline \
  --manifest-path research/m61_dickson_m5_20261204/identity/Cargo.toml \
  --bin independent_check -- \
  research/m61_dickson_m5_20261204/identity/evidence
```

Issuance and replay remain pending until the paired native panel finishes.
