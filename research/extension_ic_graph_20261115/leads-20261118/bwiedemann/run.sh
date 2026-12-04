#!/usr/bin/env bash
# Reproduce the bwiedemann F5 measurement. Count-only; deterministic verdict.
set -euo pipefail
LEAD="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$LEAD/../../../.." && pwd)"   # crypto repo root

# 1. The canonical block Wiedemann source must be unchanged.
( cd "$ROOT" && sha256sum -c "$LEAD/SOURCES.sha256" | grep block_wiedemann.rs )

# 2. Build the pinned harness (offline if the registry cache is present).
( cd "$LEAD/dev/harness" && (cargo build --release --offline || cargo build --release) )

# 3. Run and collect the op counts.
mkdir -p "$LEAD/runs"
"$LEAD/dev/harness/target/release/bw_f5" | gzip -9 > "$LEAD/runs/raw.jsonl.gz"

# 4. Analyze -> analysis.json.
python3 "$LEAD/analyze.py" "$LEAD/runs/raw.jsonl.gz" > "$LEAD/runs/analysis.json"

# 5. Figures + report (optional; needs matplotlib + pandoc + chromium).
if command -v python3 >/dev/null && [ -f "$LEAD/runs/report/make_figures.py" ]; then
  ( cd "$LEAD/runs/report" && python3 make_figures.py ) || echo "figures skipped"
fi
echo "done; see runs/analysis.json"
