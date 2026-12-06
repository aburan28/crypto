#!/bin/sh
# Frozen run of PROTOCOL.md: main arm (seed 20261204), A/A arm (seed 20261205), controls.
# One output file per job; at most 4 jobs at once; the slowest (S3 main) jobs start first.
set -eu
cd "$(dirname "$0")"
mkdir -p data
{
  for p in 509 503 499 457; do echo "main $p 20261204"; done
  echo "main 509 20261205"
  for p in 241 251 229 239 97 107 101 103; do echo "main $p 20261204"; done
  echo "main 251 20261205"; echo "main 101 20261205"
  for p in 97 107 101 103 241 251 229 239 457 499 509 503; do echo "control $p 20261204"; done
} > data/jobs.txt
xargs -P 4 -L 1 ./run_job.sh < data/jobs.txt 2>> data/run.err || true
echo "all done $(date -u +%FT%TZ)" >> data/run.log
