# Rust tensor loop-order differential checks

This fixed, deterministic correctness screen compares the merged Rust
tensor-loop implementation with the pre-change baseline on 2,560 generated
small grids. It does not measure performance. The source is
[`examples/split_domain_axis_checks.rs`](../../examples/split_domain_axis_checks.rs).
The baseline is the exact source copy retained in the axis experiment; the
optimized module is included from the production source. Both share the same
library helpers.

The five fields are 2, 3, 101, 65519, and 4294967291, with 512 cases per
field. Each case has one to four variables and distinct domain elements,
with independently selected widths from one to `min(p, 3)`. Polynomial
classes cycle through zero, one, planted-factor, and random sparse inputs;
the generator also permits zero coefficients and duplicate monomials. The
fixed master is `0x92ac4fe13b7705d9`; each case starts its SplitMix64 state at
`master ^ rotate_left(p, 17) ^ (index * 0xd1342543de82ef95 mod 2^64)`.
The source defines the exact domain and polynomial generation and the
length-prefixed SHA-256 encoding of inputs and returned bases.

For every valid case the runner compares the complete returned results and
enumerates the domain grid with separate `u128` arithmetic. It checks the
reported point count and that every basis polynomial vanishes at each input
zero. It additionally compares six malformed or unsupported cases per field.
These are producer-written checks, not an independent review or a proof for
all supported inputs. `[pcc:unverified]`

The source SHA-256 before the run is
`f3eccf25dfac8a8d9e0b3c9185c0ae767342be590e2d4a447dcc3660bf4e88ee`;
the optimized module SHA-256 is
`0563a1e407dc80388229532eba8f2df126be8383174d406cbbb1ced9d5ae99d4`;
the baseline module SHA-256 is
`4330151c1626eec5170485e559bf5a3e83d9226b98da1f7dda5b2647aced22d1`.
The initial overflow-checked binary SHA-256 is
`715f4b729452299be2ee952bfe3a795d6bfc476a3e75fd1ad8a2cd6fde0adbdc`.
It links a prebuilt helper library with SHA-256
`ad35fa4cc0a5e1bd31bf2a3759ef57cf3261c4bdbcb1a5c049b50d52c634f22a`;
the helper library's complete source revision is not independently pinned.
A clean source build and separate review remain necessary.

## Local result

The [run report](run-20261207T2320Z/report.pdf) and adjacent files retain the
producer-written replay. All 2,560 generated cases returned identical full
bases and matched the direct grid point count; the six refusal checks per
field also agreed. The 30 refusal checks include a repeated non-prime control.
The runner visited 16,212 grid points, of which 7,808 satisfied the input
polynomial. A second execution produced identical summary bytes. These checks
have not had independent review and do not prove correctness for all allowed
inputs. `[pcc:unverified]`

The output and repeat SHA-256 are both
`fcbba6cf84a9ca043c22cda6a34f0541f43f0d1c34824a518ac89bb931a87520`.
The run used `tools/isolated_bench.py busy -- nice -n 19 timeout 120s` around
the pinned Rust executable to respect the local benchmark lock; no timing
data is used. Both commands exited successfully.

Build with `cargo build --release --example split_domain_axis_checks`, then
run `target/release/examples/split_domain_axis_checks` to print one row per
field. The initial local binary was built with rustc 1.100.1, `-C opt-level=3`
and `-C overflow-checks=yes`. Preserve output and errors; an assertion or a
failed process invalidates the check. There is no timing claim from this run.
