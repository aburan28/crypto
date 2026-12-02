#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
test "$#" -eq 1
test ! -e "$1"
mkdir -p "$(dirname "$1")"
mkdir "$1"
out=$(cd "$1" && pwd)
parent=$(cd ../nist_cover_three_tests_20261116 && pwd)

run_stage() {
    local label=$1
    shift
    python3 resource_time.py "$out/$label-resource.json" "$@"
}

run_stage correspondence bash "$parent/correspondence_audit_20261124/run.sh" "$out/correspondence"
run_stage composition bash "$parent/composition_verification_20261126/run.sh" "$out/composition"
run_stage composition-references bash "$parent/composition_verification_20261126/check-references.sh" "$out/composition-references"
run_stage km-extract bash "$parent/km_pushforward_20261126/run.sh" "$out/km-extract"
run_stage km-eval bash "$parent/km_pushforward_20261126/run-eval.sh" "$out/km-eval" "$out/km-extract"
run_stage km-class-only bash "$parent/km_pushforward_20261126/check-class-only.sh" "$out/km-extract" "$out/km-eval" "$out/km-class-only"
sha256sum run-map-replays.sh resource_time.py > "$out/orchestrator-source-manifest.sha256"
