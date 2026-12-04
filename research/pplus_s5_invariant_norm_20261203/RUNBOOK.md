# Local replay runbook

Standing: `[pcc:unverified]`. These commands reproduce a deterministic
structural certificate; they do not execute an ECDLP target.

## Frozen environment

```text
source commit: b45388a4a8d8a8ab7c5e121bf194874f61e7a8c3
rustc: 1.100.0 (0ef1bc386 2026-11-09)
cargo: 1.100.0 (3acc79c0c 2026-11-05)
Lean: 4.34.1, commit 5045d0056413266e57c625dcd7c365b10e377c52
Lake: 5.0.0-src+5045d00
CPU affinity: logical CPU 0
RSS cap: 1073741824 bytes for each individual process
wall cap: 600 seconds per command
algorithm seed manifest: null
zero knowledge: 0
```

The exact immutable commands are embedded in every `*.cap.txt` receipt. Run
from the repository root. `CAP` names a previously built copy of the native
watchdog; rebuilding it is bootstrapping, not a certificate execution.

## Clean native build and execution

```sh
CAP=/dev/shm/pplus-s5-invariant-target/release/invariant_norm_capped
REPLAY_TARGET=/dev/shm/pplus-s5-invariant-replay-target
EVIDENCE=research/pplus_s5_invariant_norm_20261203/evidence-local/replay

mkdir -p "$REPLAY_TARGET" "$EVIDENCE"

"$CAP" --rss-bytes 1073741824 --timeout-secs 600 \
  --receipt "$EVIDENCE/release-build.cap.txt" -- \
  taskset -c 0 script -q -e -c \
  'env CARGO_HOME=/dev/shm/pplus-s5-cargo-home CARGO_TARGET_DIR=/dev/shm/pplus-s5-invariant-replay-target TMPDIR=/dev/shm/pplus-s5-tmp CARGO_BUILD_JOBS=1 cargo build --release --locked --bins --manifest-path research/pplus_s5_invariant_norm_20261203/native/Cargo.toml' \
  "$EVIDENCE/release-build.typescript"

REPLAY_CAP="$REPLAY_TARGET/release/invariant_norm_capped"

"$REPLAY_CAP" --rss-bytes 1073741824 --timeout-secs 600 \
  --receipt "$EVIDENCE/producer.cap.txt" -- \
  taskset -c 0 script -q -e -c \
  "$REPLAY_TARGET/release/invariant_norm_producer $EVIDENCE/producer.tsv" \
  "$EVIDENCE/producer.typescript"

"$REPLAY_CAP" --rss-bytes 1073741824 --timeout-secs 600 \
  --receipt "$EVIDENCE/verifier.cap.txt" -- \
  taskset -c 0 script -q -e -c \
  "$REPLAY_TARGET/release/invariant_norm_verifier $EVIDENCE/producer.tsv $EVIDENCE/verifier.txt" \
  "$EVIDENCE/verifier.typescript"
```

The replay build produced byte-identical producer and verifier binaries; both
primary output files also match byte-for-byte.

## Lean proof gate

```sh
env ELAN_HOME=/dev/shm/pplus-s5-elan \
  PATH=/dev/shm/pplus-s5-elan/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin \
  TMPDIR=/dev/shm/pplus-s5-tmp LEAN_NUM_THREADS=1 \
  tools/lean/proof-gate.sh \
  --out research/pplus_s5_invariant_norm_20261203/evidence-local/attempt-02/lean-gate \
  research/pplus_s5_invariant_norm_20261203/lean
```

The actual command was run through the native cap wrapper; the result is
`PASS 5 thm 0 trusted`.

## Corruption and identity controls

The corruptor increments the `n=16` `invariant_slots` value. The independent
verifier rejects it with exit code 1 and creates no output receipt. The
identity issuer/checker use public certificate seeds `20261203` and
`20261204`; these do not change `seed_manifest=null` for the algorithm and do
not constitute a zero-knowledge proof.
