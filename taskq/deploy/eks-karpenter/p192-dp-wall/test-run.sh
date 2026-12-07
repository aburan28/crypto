#!/usr/bin/env bash
# Contract test of run and verify-artifacts with mock study scripts (no PARI, no AWS).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
bundle=$tmp/bundle
mkdir -p "$bundle/study/scripts" "$bundle/study/results"
printf '{"study":"mock"}\n' > "$bundle/study/dp_parallel_manifest.json"
printf '{"fixture":{}}\n' > "$bundle/study/results/deg513_ledger.json"
man_sha=$(sha256sum "$bundle/study/dp_parallel_manifest.json" | cut -d' ' -f1)
# Mock study: writes a two-rung result where serial rows are deterministic.
cat > "$bundle/study/scripts/deg513_rho_dp_parallel.py" <<PY
import json, hashlib
H = "docs/notes/p192-protocol-rerun-20261125"
man = hashlib.sha256(open(f"{H}/dp_parallel_manifest.json", "rb").read()).hexdigest()
rows = [{"rung": "ladder-28", "rep": rep, "arm": arm, "verified": True, "k": 7 + rep,
         "ops_total": 100 + rep if arm == "inproc" else 90 + rep} for rep in range(5) for arm in ("inproc", "proc4")]
rows += [{"rung": "ledger-n877", "rep": 0, "arm": "inproc_neg", "verified": True, "k": 5, "ops_total": 40}]
rows *= 1
json.dump({"schema": "p192-gate-rho-dp-parallel/v1", "dry_run": False, "manifest_sha256": man,
           "rungs": [{"name": "ladder-28"}], "secret_commitments": {"ladder-28/0": "c"}, "rows": rows,
           "reveal_all_ladder_logs_equal_committed_secret": True}, open(f"{H}/results/deg513_rho_dp_parallel.json", "w"))
PY
cat > "$bundle/study/scripts/replay_dp_parallel.py" <<'PY'
import json, sys
json.dump({"replay_rep": 0, "all_as_declared": True}, open(sys.argv[2], "w"))
PY
cat > "$bundle/study/scripts/analyze_dp_parallel.py" <<'PY'
import json, sys
D = json.load(open(sys.argv[1]))
s = {"speedup_vs_proc1": [3.5, 3.4, 3.6], "speedup_vs_inproc": [3.0, 2.9, 3.1], "measured_over_predicted": [0.9, 0.8, 1.0]}
json.dump({"rungs": [{"rung": "ladder-28", "negation": False, "wall_median_ms": {"inproc": 1.0},
           "AA_proc1b_over_proc1a": [1.0, 0.99, 1.01], "overhead_proc1a_over_inproc": [1.1, 1.0, 1.2],
           "m2": s, "m4": s}], "machine_ceiling_speedup": {"4": 3.5}, "spawn_join_median_ms": {"4": 3.0},
           "rows_seen": len(D["rows"])}, open(sys.argv[2], "w"), indent=1)
PY
cat > "$bundle/study/scripts/posthoc_dp_parallel_decomposition.py" <<'PY'
import json, sys
json.dump({"posthoc": True, "rungs": [{"rung": "ladder-28", "m2": {"work_normalised_speedup_m_B_P": [1.9, 1.8, 2.0]},
           "m4": {"work_normalised_speedup_m_B_P": [3.5, 3.4, 3.6]}}]}, open(sys.argv[2], "w"))
PY
# The L0 reference is the mock's own output (identical workload), plus its analyses.
(mkdir -p "$tmp/ref/docs/notes/p192-protocol-rerun-20261125/results" && cd "$tmp/ref" \
  && cp "$bundle/study/dp_parallel_manifest.json" docs/notes/p192-protocol-rerun-20261125/ \
  && python3 "$bundle/study/scripts/deg513_rho_dp_parallel.py" \
  && cp docs/notes/p192-protocol-rerun-20261125/results/deg513_rho_dp_parallel.json "$bundle/study/results/")
python3 "$bundle/study/scripts/analyze_dp_parallel.py" "$bundle/study/results/deg513_rho_dp_parallel.json" \
  "$bundle/study/results/deg513_rho_dp_parallel_analysis.json"
python3 "$bundle/study/scripts/posthoc_dp_parallel_decomposition.py" x "$bundle/study/results/deg513_rho_dp_parallel_posthoc.json"
printf 'protocol\n' > "$bundle/PROTOCOL.md"
revision=0123456789abcdef0123456789abcdef01234567
pins=$(cd "$bundle/study" && sha256sum dp_parallel_manifest.json scripts/*.py results/deg513_ledger.json \
  | jq -Rn '[inputs | capture("^(?<h>[0-9a-f]{64})  (?<p>.+)$") | {(.p): .h}] | add')
jq -n --arg revision "$revision" --argjson pins "$pins" \
  '{schema:"p192.dp-wall-build/v1",source_revision:$revision,scientific_run_executed:false,study_sha256:$pins}' \
  > "$bundle/build-info.json"
(cd "$bundle" && find . -type f ! -name bundle.sha256 -printf '%P\0' | sort -z | xargs -0 sha256sum > bundle.sha256)
mkdir "$tmp/fakebin"
printf '#!/usr/bin/env bash\n[[ "$1 $2" == "s3 cp" ]] && cp -R "$3." "%s/uploaded/"\n' "$tmp" > "$tmp/fakebin/aws"
chmod +x "$tmp/fakebin/aws"
mkdir "$tmp/uploaded"
build_sha=$(sha256sum "$bundle/build-info.json" | cut -d' ' -f1)
export PATH="$tmp/fakebin:$PATH" P192_DP_WALL_BUNDLE_DIR="$bundle" ISOLAB_OUTPUT_DIR="$tmp/work/results" \
  ISOLAB_RESULTS_URI=s3://isolab-results-104186811093-us-east-2/runs/test/pod/
# Negative control: a wrong build-info hash fails, still uploads a job-exit record.
mkdir -p "$tmp/work"
if "$here/run" "$revision" "$(printf 'f%.0s' {1..64})" > /dev/null 2>&1; then echo 'bad build hash accepted' >&2; exit 1; fi
jq -e '.exit_status != 0 and .scientific_run_completed == false' "$tmp/uploaded/job-exit.json" >/dev/null
rm -rf "$tmp/work" "$tmp/uploaded"; mkdir -p "$tmp/work" "$tmp/uploaded"
# Positive run (the mock's rows are 11, so the 325-row integrity check fails as designed) ...
if "$here/run" "$revision" "$build_sha" > "$tmp/run.stdout" 2> "$tmp/run.stderr"; then
  echo 'mock run with 11 rows passed the 325-row check' >&2; exit 1
fi
grep -q 'integrity checks failed' "$tmp/run.stderr"
(cd "$tmp/uploaded" && sha256sum -c SHA256SUMS >/dev/null)
jq -e '.checks.rows==11 and .checks.all_rows_verified and .checks.replay_all_as_declared' "$tmp/uploaded/run.json" >/dev/null
# Off-worker verification rejects that payload too.
if python3 "$here/verify-artifacts" "$bundle" "$tmp/uploaded" "$revision" "$tmp/verification" > /dev/null 2>&1; then
  echo 'verify-artifacts accepted a failed job' >&2; exit 1
fi
echo 'p192-dp-wall run and verifier contract OK'
