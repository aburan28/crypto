# Runner timeout cleanup amendment

Status: frozen after the first F8191 `n=4` arm timed out and before any other
F8191 arm was invoked. All evidence is `[pcc:unverified]`.

The `balanced-ssa-shared-qfff-gb` arm reached the registered 120-second wall
cap without a model or final status. It is permanently stopped at `n=4`; this
amendment does not authorize a retry.

The outer `timeout` terminated the Rust runner before it reaped cvc5. There was
no live solver afterward, but cvc5 remained defunct under the container's PID
1. The runner now installs a SIGTERM handler that forwards SIGTERM to the
active cvc5 PID. Its normal interaction-error path then waits for that child,
preserving the exact external 120-second cap without leaving a new zombie.

This changes no formula, fixture, backend option, model handling, resource
limit, stop rule or advancement rule. A forced 0.4-second F127/split control
returned timeout status 124, reported cvc5's interruption, and left the cvc5
zombie count unchanged. Because this correction follows an observed F8191
timeout, the lane remains exploratory as already required by `DEVIATIONS.md`.
