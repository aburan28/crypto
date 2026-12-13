# Auxiliary RR5 executable interface

This crate wraps the existing bounded auxiliary collector without changing its
equations, native backend, limits, trace policy or signed replay. It accepts one
JSON request on stdin and flushes one JSON record to stdout. Keep the original
request bytes, stderr and exit status alongside that record. Repeated requests
require separate invocations.
The interface does not upload records or configure a Cloudflare destination.

The collector and its dependencies use the qualified source snapshot
`bcd25017ba85f8926d9b9e2b6ce585bd9bcf2c91`. The CLI is an overlay from a separate
published commit. Its build script checks the snapshot HEAD and rejects changes
to the tracked dependency directories; the original F4 build also checks its
source-byte pins. The result records the collector revision. Keep both commits,
Cargo.lock, the binary hash and build log with any later run.

Build from a checkout containing this committed CLI. The sparse worktree below
materializes the dependency source and uses ordinary local Cargo paths:

```sh
set -euo pipefail
rr5_cli_revision=$(git rev-parse HEAD)
rr5_cli_path=research/smooth_p_plus_one_20261123/auxiliary-collector-cli
rr5_build_root=$(mktemp -d /tmp/auxiliary-rr5.XXXXXX)
git worktree add --no-checkout --detach "$rr5_build_root" bcd25017ba85f8926d9b9e2b6ce585bd9bcf2c91
git -C "$rr5_build_root" sparse-checkout init --no-cone
git -C "$rr5_build_root" sparse-checkout set --no-cone \
  '/src/' '/crates/' \
  '/examples/prime31_rr5_quartic.rs' \
  '/research/prime31_f4_admission_20261121/RUN66_Y7_EXTRA168.csv' \
  '/research/prime31_four_summand_20261122/scaling-b677/PROTOCOL.md' \
  '/research/smooth_p_plus_one_20261123/auxiliary-isogeny/' \
  '/research/smooth_p_plus_one_20261123/auxiliary-rr5/' \
  '/research/smooth_p_plus_one_20261123/auxiliary-collector/' \
  '/research/prime31_four_summand_20261122/native/' \
  '/research/prime31_ic_20261115/native/'
mkdir -p "$rr5_build_root/$rr5_cli_path"
git archive "$rr5_cli_revision:$rr5_cli_path" | tar -x -C "$rr5_build_root/$rr5_cli_path"
CARGO_TARGET_DIR="$rr5_build_root/target" cargo +1.99.1 build --release --locked \
  --manifest-path "$rr5_build_root/$rr5_cli_path/Cargo.toml"
```

Run the input check with the supplied public F31 software fixture, using the
same variables:

```sh
"$rr5_build_root/target/release/auxiliary-rr5-cli" --check < "$rr5_build_root/$rr5_cli_path/fixture-f31.json"
```

`--check` validates input geometry and builds the auxiliary chain and actual
target-lifted base. Its output is `input_checked`, with no solver result. It does
not construct the collector's full equations or establish that a chart is
supported. `--collect` calls the unchanged native collector and retains its full
result, including prepared equations, assignments, valid relation prefixes,
replay errors, traversal counters and incomplete statuses. Use that mode only
under the study's experiment admission requirements; the software checks here
exercise only its pre-driver refusal paths.

The request schema is `auxiliary-rr5-request/v1`; all fields are explicit and
unknown fields are rejected, including scalar hints. `target` is a coordinate
pair or explicit `null` for the identity chart. `presentation` is `dense` or
`chained`. The auxiliary implementation restricts fields to F7, F31, F127 and
F8191, checks its generator's full auxiliary order and permits depths 1 through
6 that leave image order at least four. Target curve order `n` is carried as
metadata; this interface does not certify that order or the target subgroup.

Input is limited to 65,536 bytes. Collector budgets are 1 through 60,000 ms,
term limits 1 through 20,000 and assignment limits 1 through 4096. The collector's
budget starts after base setup; an external process deadline must cover setup,
serialization and IO too. A future cost comparison must also charge those
phases, all failed calls, rank/linear algebra and final scalar replay. No timing
ratio or full-cost result is produced by this interface.

Exit status: 0 for an input check or a native complete/empty result; 3 for a
native incomplete/refused result; 2 for usage, input or setup errors; 1 for an
output failure. Never interpret exit 0 from `--check` as a completed collection.
An external timeout or truncated output supplies no complete-answer evidence.

Software validation:

```sh
CARGO_TARGET_DIR="$rr5_build_root/target" cargo +1.99.1 test --release --locked \
  --manifest-path "$rr5_build_root/$rr5_cli_path/Cargo.toml"
```

`fixture-distinct-f31.json` uses the target curve y²=x³+16x, obtained from
the auxiliary curve by (x,y) → (4x,8y). Its geometry control checks the supplied
generator and order on this public toy fixture and checks that the eight
auxiliary x-coordinates filter to four target points. It is an input-check
control, not an admitted collection experiment or a general subgroup check.

The tests cover strict and bounded input, matched and distinct base serialization, invalid
geometry/limits, identity and target-in-base refusal, and flushed JSON output.
They make no F4 calls on a supported target. The original supplied-witness
collector tests remain separately recorded under `auxiliary_collector_v1`.

The December 11 software qualification is recorded in [VALIDATION.json](VALIDATION.json):
eight tests passed, the release build passed, both fixture input checks exited 0
with zero engine calls, and a wrong-snapshot build-guard control was rejected.
The receipt binds the exact CLI and collector commits, lockfile, binary hash,
native source inventory and raw outputs. Earlier setup failures and the corrected
distinct-target fixture failure remain in `evidence/`.

Sources: the existing `../AUXILIARY_COLLECTOR.md` protocol, `../auxiliary-collector`
and `../auxiliary-rr5` source, and Petit–Kosters–Messeng, PKC 2016 sections 3.2/3.4.
This is a transport interface for established auxiliary-isogeny/RR5 machinery.
