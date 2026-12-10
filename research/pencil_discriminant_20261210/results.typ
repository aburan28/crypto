#set page(paper: "a4", margin: 17mm)
#set text(size: 10.5pt)
#set heading(numbering: "1.")

= Pencil-discriminant local toy execution

*Date:* 2026-12-10 \
*Execution PR:* https://github.com/isogeny-labs/crypto/pull/7611 \
*Standing:* two frozen public toy cases executed locally; all results `[pcc:unverified]`.

== Scope

The native Rust harness ran on a local arm64 host with rustc 1.93.1. These were non-isolated correctness and mechanism diagnostics, not benchmarks. No wall time, cross-unit cost ratio, matched-rho comparison or cryptographic-scale conclusion is reported.

The checkpoint token remained expired at `2026-12-01T17:10:14Z`. The user explicitly authorized a one-time checkpoint bypass for these two local cases and the required deterministic replay. No checkpoint upload or EKS job occurred. All seven release-mode tests passed before execution.

== Inputs and controls

#table(
  columns: (1.2fr, 0.7fr, 1fr, 1fr, 0.8fr, 0.8fr, 0.8fr),
  inset: 5pt,
  [*case*], [*p*], [*seed*], [*curve (a,b)*], [*sampled*], [*rank*], [*degree*],
  [development], [127], [20261210], [(78,118)], [32], [3], [12 (31/31)],
  [holdout], [8191], [20261211], [(3941,6265)], [32], [3], [12 (32/32)],
)

Basis covariance, planted-gcd and malformed-input controls passed in both cases. Development had one degenerate pencil and 31 computed discriminants; holdout had none and 32 computed discriminants. The development replay was byte-identical. It was a same-source deterministic replay, not independent verification.

== Observed outcomes

#table(
  columns: (1.1fr, 0.8fr, 0.9fr, 0.9fr, 0.8fr, 0.8fr, 0.9fr),
  inset: 5pt,
  [*case*], [*collisions*], [*coordinate artifacts*], [*shared pairs*], [*candidates*], [*relations*], [*verdict*],
  [development], [0], [9], [2], [4], [0], [negative inverse],
  [holdout], [0], [0], [0], [0], [0], [inconclusive: no shared factor],
)

#figure(
  image("results.svg", width: 100%),
  caption: [Observed counts read directly from the two raw JSON records.],
)

== Interpretation

*Development (p=127).* Nine raw gcd matches were coordinate artifacts. Two common-frame shared-factor pairs produced four candidates, but zero passed exact `Q+R+P=O` curve arithmetic. This is the protocol's negative shared-factor-inverse outcome at this case only.

*Holdout (p=8191).* No common-frame shared factor occurred, so the inverse was not exercised. The `inconclusive_no_shared_factor` verdict is retained despite passing controls.

*Closure.* Positive closure is not established. The experiment covers two sizes, recovers no exact relation and supplies neither sufficient rank nor the fully charged `C/R <= 0.90` comparison. It does not establish universal nonexistence or any performance result.

== Reproduction and evidence

From `native/pencil-discriminant/`, run the commands in `RUN.md`, redirecting development output to `../../runs/development-p127.json` and holdout output to `../../runs/holdout-p8191.json`. Repeat the development command into `development-p127.replay.json` and compare with `cmp`.

#table(
  columns: (1.4fr, 1fr, 1fr, 1fr, 1fr),
  inset: 5pt,
  [*case*], [*reference checks*], [*discriminant evals*], [*resultants*], [*gcd calls*],
  [development], [7440], [403], [403], [465],
  [holdout], [7936], [416], [416], [496],
)

SHA-256 digests:
#set text(size: 8.5pt)
```text
2cbd2889efecafca714f6316f71af665401b9cdf6837235d1b4f1a4d62bd75f0  development-p127.json
2cbd2889efecafca714f6316f71af665401b9cdf6837235d1b4f1a4d62bd75f0  development-p127.replay.json
0b9e54011253619af594f36e355aef6d8cc6178c3262b8024510adf0379786b7  holdout-p8191.json
```
