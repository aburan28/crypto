# Degree311 quadratic-input bridge

The complete quadratic-input qualification and fresh-source semantic replay
pass: all 48 toy points agree with direct Vélu, and all 23 P192 checks pass,
including the actual Round72 shift and signed translations. Its evaluation
records 947 extension multiply calls, 938 add calls and one inversion, including
both curve guards. These are exact interface counts, not timing weights.
[Results](RESULTS.md), [results PDF](RESULTS.pdf), [run report](RUN.pdf),
[raw records](publication/MANIFEST.json), and [protocol](PROTOCOL.md).
The [source report](SOURCE.pdf) preserves the historical pre-run checkpoint.
Public transport and the source/codomain Round72 extraction experiment remain
unrun and are the next obligation.

The new `bridge.cpp` reuses the frozen GMP replay arithmetic without changing
its base-only evaluator. It reconstructs the supplied degree311 map over Fp5,
then evaluates its descended D/N/M over Fp2. No Fp10 evaluator is required.
Normalization, source/codomain equations, poles, signs and public labels are
explicit checks. This is shared-arithmetic qualification, not independent
arithmetic replication or a complete scalar extractor.

Build from the repository root:

```sh
bash research/p192_degree311_quadratic_bridge_20261130/build.sh
# Limited development only; output must not already exist:
research/p192_degree311_quadratic_bridge_20261130/build/bridge --dev OUTPUT.json
```

After source publication and frozen-executable/input verification, under a
newly opened run record:

```sh
python3 tools/benchrec.py run RECORD -- bash research/p192_degree311_quadratic_bridge_20261130/run-local.sh
bash research/p192_degree311_quadratic_bridge_20261130/qualify.sh
```

The transport interface is `bridge --transport INPUT.json OUTPUT.json`.
It accepts exactly `p,D,a,b,r,G,Q,P,U,alpha,beta,coverage,width`, maps all four
points and curve coefficients, and preserves public labels and layout.
`OUTPUT.json.receipt.json` records setup, guards and conversion costs.
No generating scalar is accepted or emitted in the solver input. This CLI
has not yet been exercised on public Round72 input; the separate complete
P192 qualification does not establish that interface.

Dependencies: g++14.2, GMP6.3.0, OpenSSL3.5.7, nlohmann JSON3.11.3 at
`/workspace/.p192-replay-deps/nlohmann/json.hpp` (override `JSON_INCLUDE`).
The replay source, fixtures, libraries and copied qualifier are frozen in
`FROZEN_INPUTS.sha256`. `publication/qualifier.gz` preserves the copied binary;
its reconstruction instructions are in `publication/CUSTODY.txt`.
Builds on other machines need matching or explicitly reported dependencies;
no timing portability is asserted. Existing local/Git custody applies.

The broad Rust library attempt inherited from the preceding study ended by
SIGKILL with 52 observed failures and no final summary. It is retained in the
previous study's development directory and is not a native bridge pass.
The old native four-arm experiment/replay remains separate and complete.
