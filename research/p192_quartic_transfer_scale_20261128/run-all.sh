#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
test "$#" -eq 1
test ! -e "$1"
mkdir -p "$(dirname "$1")"
mkdir "$1"
out=$(cd "$1" && pwd)
start=$(date +%s%N)
python3 resource_time.py "$out/relations-resource.json" bash run-relations.sh "$out/relations"
bash run-map-replays.sh "$out/map-replays"
end=$(date +%s%N)
python3 - "$start" "$end" > "$out/total-wall.json" <<'PY'
import json,sys
print(json.dumps({"wall_seconds":(int(sys.argv[2])-int(sys.argv[1]))/1_000_000_000},separators=(",",":")))
PY
sha256sum run-all.sh run-relations.sh run-map-replays.sh resource_time.py scaled_relation.cpp scaled_checker.cpp PROTOCOL.md > "$out/orchestrator-source-manifest.sha256"
