#!/usr/bin/env bash
set -euo pipefail

repo="$(git rev-parse --show-toplevel)"
bin="${1:-$repo/tools/b0-ext-solvers/target/release/b0-ext-solvers}"
data="$repo/tools/b0-ext-solvers/testdata"

[ -x "$bin" ] || { echo "missing wrapper: $bin" >&2; exit 2; }

cms_sat="$("$bin" --solver cms --file "$data/sat.cnf" --budget 100000 --model-vars 2)"
cms_unsat="$("$bin" --solver cms --file "$data/unsat.cnf" --budget 100000 --model-vars 1)"
cms_xor_sat="$("$bin" --solver cms --file "$data/xor-sat.xnf" --budget 100000 --model-vars 2)"
cms_xor_unsat="$("$bin" --solver cms --file "$data/xor-unsat.xnf" --budget 100000 --model-vars 2)"
cadical_sat="$("$bin" --solver cadical --file "$data/sat.cnf" --budget 100000 --model-vars 2)"
cadical_unsat="$("$bin" --solver cadical --file "$data/unsat.cnf" --budget 100000 --model-vars 1)"

jq -e '.solver == "cryptominisat" and .status == "sat" and .model == "11" and .xor_rows == 0' <<<"$cms_sat" >/dev/null
jq -e '.solver == "cryptominisat" and .status == "unsat"' <<<"$cms_unsat" >/dev/null
jq -e '.solver == "cryptominisat" and .status == "sat" and .model == "10" and .xor_rows == 1' <<<"$cms_xor_sat" >/dev/null
jq -e '.solver == "cryptominisat" and .status == "unsat" and .xor_rows == 1' <<<"$cms_xor_unsat" >/dev/null
jq -e '.solver == "cadical" and .status == "sat" and .model == "11" and .xor_rows == 0' <<<"$cadical_sat" >/dev/null
jq -e '.solver == "cadical" and .status == "unsat"' <<<"$cadical_unsat" >/dev/null

set +e
"$bin" --solver cadical --file "$data/xor-sat.xnf" --budget 100000 --model-vars 2 >/dev/null 2>&1
cadical_xnf_exit=$?
set -e
[ "$cadical_xnf_exit" -eq 3 ] || { echo "CaDiCaL XNF rejection exit $cadical_xnf_exit != 3" >&2; exit 1; }

for record in "$cms_sat" "$cms_unsat" "$cms_xor_sat" "$cms_xor_unsat" "$cadical_sat" "$cadical_unsat"; do
  jq -e '.schema == "prime31.selector-external-solver-record/v1" and
    .requested_conflict_budget == 100000 and .effective_conflict_budget == 100000 and
    .conflicts >= 0 and .decisions >= 0 and .propagations >= 0 and
    (.peak_rss_bytes | type == "number") and
    (.forbidden | [.[]] | all(. == 0))' <<<"$record" >/dev/null
done

printf '%s\n' 'external solver wrapper controls: PASS'
