#!/usr/bin/env bash
# Thin orchestration (PROTOCOL.md). Each process runs under an address-space cap
# and a wall budget; a killed process is logged in data/run_manifest.txt as a
# resource limit and the run goes on.
set -u
cd "$(dirname "$0")"
B=harness/target/release/bdj_harness
AS=$((12 * 1024 * 1024 * 1024))
M=data/run_manifest.txt
echo "bdj_harness sha256 $(sha256sum $B | cut -d' ' -f1) $(date -u +%FT%TZ) $*" >> $M
go() { # budget_s cmd...
  local b=$1; shift
  echo "start $(date -u +%FT%TZ) $*" >> $M
  prlimit --as=$AS timeout "$b" $B "$@" 2>> data/run.log
  echo "exit=$? end $(date -u +%FT%TZ) $*" >> $M
}
case "${1:-}" in
  census)
    go 14400 census data/census_d2s.jsonl 3 D2S first,hash,rsub,hisub 54 57 60
    go 14400 census data/census_d2s23.jsonl 3 D2S23 first,hash 57 60
    go 14400 d2census ../binary-descent-2lp-20261127/data/runs_d2.jsonl data/census_d2.jsonl 3 51 54 ;;
  solve) go 28800 solve protocol.json data/runs_solve.jsonl 3 ;;
  replay) # n=30-free control: one n=57 hash case rerun from the frozen manifest
    tmp=$(mktemp); jq '.rungs=[.rungs[]|select(.n==57)|.cases=[[0,0]]|.run_arms=["D2SH"]]' protocol.json > "$tmp"
    go 7200 solve "$tmp" data/replay_solve.jsonl 1; rm -f "$tmp" ;;
  *) echo "usage: run.sh census|solve|replay"; exit 2 ;;
esac
