#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
test "$#" -eq 1
test ! -e "$1"
mkdir -p "$(dirname "$1")"
mkdir "$1"
out=$(cd "$1" && pwd)
parent=$(cd ../nist_cover_three_tests_20261116 && pwd)
start=$(date +%s%N)
bash run-relations.sh "$out/relations"
mkdir "$out/map-replays"
bash "$parent/correspondence_audit_20261124/run.sh" "$out/map-replays/correspondence"
bash "$parent/composition_verification_20261126/run.sh" "$out/map-replays/composition"
bash "$parent/composition_verification_20261126/check-references.sh" "$out/map-replays/composition-references"
bash "$parent/km_pushforward_20261126/run.sh" "$out/map-replays/km-extract"
bash "$parent/km_pushforward_20261126/run-eval.sh" "$out/map-replays/km-eval" "$out/map-replays/km-extract"
bash "$parent/km_pushforward_20261126/check-class-only.sh" "$out/map-replays/km-extract" "$out/map-replays/km-eval" "$out/map-replays/km-class-only"
end=$(date +%s%N)
python3 - "$start" "$end" > "$out/total-wall.json" <<'PY'
import json,sys
print(json.dumps({"wall_seconds":(int(sys.argv[2])-int(sys.argv[1]))/1_000_000_000},separators=(",",":")))
PY
sha256sum run-all.sh run-relations.sh resource_time.py scaled_relation.cpp scaled_checker.cpp PROTOCOL.md > "$out/orchestrator-source-manifest.sha256"
