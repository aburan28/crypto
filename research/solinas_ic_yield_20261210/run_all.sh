#!/bin/sh
# Thin orchestration: every frozen spec into sessions/, counts only (L0). Resumable: a complete session is skipped.
set -u
cd "$(dirname "$0")"
E=${ECBENCH:-../../target/release/ecbench}
mkdir -p sessions logs
for s in A20 B20 B22 A24 B24 B26 A28; do
  if [ -f sessions/$s/session.json ] && grep -q '"status": *"complete"' sessions/$s/session.json; then continue; fi
  rm -rf sessions/$s
  echo "$s start $(date -u +%FT%TZ)" >> logs/run.log
  $E run --spec specs/spec-$s.json --out sessions/$s --cpus none --allow-busy --quiet --lock /tmp/ic-yield.lock >> logs/$s.out 2>&1
  echo "$s end $(date -u +%FT%TZ) rc=$?" >> logs/run.log
done
echo "all done $(date -u +%FT%TZ)" >> logs/run.log
