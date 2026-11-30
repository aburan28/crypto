# Guarded signed extension-point jets

Tracked in [PR6100](https://github.com/isogeny-labs/crypto/pull/6100), following
merged guarded-jet results [PR6098](https://github.com/isogeny-labs/crypto/pull/6098).

The existing extension jet formula is being adapted to complete signed Fp2
points, with canonical/source/target guards and separate conversion/arithmetic
ledgers. [PROTOCOL.md](PROTOCOL.md) fixes all main scopes and controls.
The native source is implemented, reviewed and frozen after a warning-free O3
build; no scientific mode has run for this candidate. Full-order scalar extraction remains open.
