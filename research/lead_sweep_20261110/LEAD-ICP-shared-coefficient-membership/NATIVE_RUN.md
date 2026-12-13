# Native census runbook

All commands run from the repository root. `STUDY` names this directory. The
census is single-threaded correctness/yield evidence, not a benchmark. Output
files use create-new semantics; do not delete or overwrite a failed or completed
run to make another attempt.

```bash
STUDY=research/lead_sweep_20261110/LEAD-ICP-shared-coefficient-membership
cargo fmt --check --manifest-path "$STUDY/native/Cargo.toml"
cargo test --release --manifest-path "$STUDY/native/Cargo.toml"
cargo clippy --release --manifest-path "$STUDY/native/Cargo.toml" --all-targets -- -D warnings
cargo build --release --locked --manifest-path "$STUDY/native/Cargo.toml"
cargo test --release --lib
```

Freeze the source and executable identities before the first census call:

```bash
git rev-parse HEAD
sha256sum \
  "$STUDY/NATIVE_PROTOCOL.md" \
  "$STUDY/seed-manifest.json" \
  "$STUDY/native/Cargo.toml" \
  "$STUDY/native/Cargo.lock" \
  "$STUDY/native/src/lib.rs" \
  "$STUDY/native/src/main.rs" \
  "$STUDY/native/target/release/shared-coefficient-membership"
rustc --version
uname -a
lscpu
free -b
```

Complete and push `.resume/RESUME.md` before either census command. The legacy
checkpoint bucket is disabled; use the verified clyde-frog route explicitly:

```bash
CHECKPOINT_AWS_PROFILE=isogeny CHECKPOINT_AWS_REGION=us-west-2 \
  CHECKPOINT_BUCKET=clyde-frog scripts/checkpoint.sh gate
CHECKPOINT_AWS_PROFILE=isogeny CHECKPOINT_AWS_REGION=us-west-2 \
  CHECKPOINT_BUCKET=clyde-frog scripts/checkpoint.sh push
```

The primary and replay are two executions of the same frozen deterministic
computation for replay only; neither is a new scientific arm or a retry used to
select an outcome.

```bash
BIN="$STUDY/native/target/release/shared-coefficient-membership"
"$BIN" selftest > "$STUDY/evidence/native-cli-selftest.json"

"$BIN" census \
  --manifest "$STUDY/seed-manifest.json" \
  --trials-out "$STUDY/evidence/native-census-trials.jsonl" \
  --summary-out "$STUDY/evidence/native-census-summary.json" \
  > "$STUDY/evidence/native-census-stdout.json" \
  2> "$STUDY/evidence/native-census.stderr"

"$BIN" census \
  --manifest "$STUDY/seed-manifest.json" \
  --trials-out "$STUDY/evidence/native-census-replay-trials.jsonl" \
  --summary-out "$STUDY/evidence/native-census-replay-summary.json" \
  > "$STUDY/evidence/native-census-replay-stdout.json" \
  2> "$STUDY/evidence/native-census-replay.stderr"

"$BIN" compare \
  --left-trials "$STUDY/evidence/native-census-trials.jsonl" \
  --right-trials "$STUDY/evidence/native-census-replay-trials.jsonl" \
  --left-summary "$STUDY/evidence/native-census-summary.json" \
  --right-summary "$STUDY/evidence/native-census-replay-summary.json" \
  --out "$STUDY/evidence/native-census-replay-comparison.json"
```

Retain exact bytes and hashes, then upload policy-selected raw evidence and
verify the remote objects:

```bash
sha256sum "$STUDY"/evidence/* > "$STUDY/evidence/SHA256SUMS"
AWS_PROFILE=isogeny ARTIFACTS_REMOTE=s3://clyde-frog/store \
  python3 tools/artifacts/artifacts.py push "$STUDY/evidence"
AWS_PROFILE=isogeny ARTIFACTS_REMOTE=s3://clyde-frog/store \
  python3 tools/artifacts/artifacts.py verify "$STUDY/evidence" --remote
git add "$STUDY/evidence/.artifacts.json" "$STUDY/evidence/.gitignore"
```

The compact summary, replay comparison, run manifest, report SVG/PDF, and artifact
manifest are committed. The large per-trial JSONL files remain content-addressed
in the artifact store. No wall-clock ratio, solver ranking, PCC identifier, or
`m=3` cost conclusion is emitted by this runbook.
