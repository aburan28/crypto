# Round72 public-coordinate coverage and cost test

Tracking [PR6117](https://github.com/isogeny-labs/crypto/pull/6117) merged before
implementation publication. The separate native adapter is implemented, source
reviewed, compiled without diagnostics and frozen. No scientific mode has run. The fixed protocol keeps the same three historical
public coordinates, expands coverage to1024 and4096, and retains all four native
arms. Every case has a charged sequential reference, zero-denominator control
and rejected-label invocation. Fresh replay and incomplete/corrupt-record controls
must pass before reporting a qualified result.

See [PROTOCOL.md](PROTOCOL.md). This tests bounded coverage and cost growth.
Full-order scalar extraction, a priced coordinate selector and cheap same-curve
CM action remain open.
