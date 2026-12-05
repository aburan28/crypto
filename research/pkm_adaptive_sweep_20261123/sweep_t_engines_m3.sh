#!/usr/bin/env bash
# m = 3 companion to sweep_t_engines.sh: per-call cost of resgcd, grid and F4 (chain) against t.
# usage: [TS="3 4 ..."] [HALF=1] [NTT=1] [NOF4=1] [ONLY="label|label"] [TIMEOUT=900] [NT=trials] [BITS=16] sweep_t_engines_m3.sh BIN OUT.jsonl   (HALF=1 adds engine=resgcd,gcd=half)
set -u
BIN=$1; OUT=$2; SEED=20261400; BITS=${BITS:-16}
# Resume admission: a call is skipped only when OUT already holds a row with the
# same config_sha256 (binary hash, label, t, factor base, oracle, trials, seed,
# timeout, bits) and disposition "measured". Censored or failed rows are kept
# and never count as done. Rows written before this rule have no config_sha256
# and therefore never satisfy it.
# Attempts: each call reserves a fresh directory OUT.raw/<label>_t<t>_<cfg12>_a<N>/
# with an atomic mkdir, choosing the lowest N whose directory does not exist and
# that no legacy flat raw file (<prefix>_a<N>.* or <prefix>_a<N>_*) uses. A START
# receipt (config fields, binary hash, start time) is written there before the
# bench is launched, and bench stdout/stderr go to bench.json / bench.stderr in
# that directory. A crash before the terminal row leaves the directory with
# START and no END; it is never reused or truncated, and the retry takes N+1.
# The terminal row is appended under flock(OUT.lock) and carries the SHA-256 of
# bench.json; END is written after the append.
# Dispositions: measured  = exit 0, or exit 1 with status "incomplete" and the
#                           trial budget exhausted (expected: --max-trials stops
#                           before a logarithm is recovered, so `ic` exits 1),
#                           AND the record is well formed: instance present,
#                           targets_tried >= 1 (== max_trials when exhausted),
#                           relations_found and solver ops present, and the
#                           arm's own counters present (resgcd arms: tree and
#                           gcd fp mults; grid: pkm_grid_fp_mults_uncharged;
#                           F4 has no arm-specific counter);
#               censored  = timeout (124) or solver budget exceeded;
#               error     = anything else (including unparsable or malformed output).
# "measured" means the counters are admissible for comparison; it is not a
# solve (bench_status says whether a logarithm was recovered) and not a replay.
run() { # label t fb oracle max_trials aux_seed
  local t0 t1 res ec cfg att disp raw sha pre rawsha
  if [ -n "${ONLY:-}" ] && ! [[ "$1" =~ ^(${ONLY})$ ]]; then return 0; fi
  sha=$(sha256sum "$BIN" | cut -d' ' -f1)
  cfg=$(printf '%s\n' "$sha" "$1" "$2" "$3" "$4" "$5" "$SEED" "${TIMEOUT:-900}" "$BITS" | sha256sum | cut -d' ' -f1)
  if [ -f "$OUT" ] && jq -e --arg c "$cfg" 'select(.config_sha256==$c and .disposition=="measured")' "$OUT" 2>/dev/null | grep -q .; then return 0; fi
  mkdir -p "$OUT.raw"; pre="$OUT.raw/$1_t$2_${cfg:0:12}"; att=1
  while :; do
    if ! compgen -G "${pre}_a${att}.*" >/dev/null && ! compgen -G "${pre}_a${att}_*" >/dev/null \
       && mkdir "${pre}_a${att}" 2>/dev/null; then break; fi
    att=$((att + 1))
  done
  raw="${pre}_a${att}"
  jq -cn --arg label "$1" --argjson t "$2" --arg fb "$3" --arg or "$4" --argjson mt "$5" --arg aux "${6:-}" --arg sha "$sha" \
     --arg cfg "$cfg" --argjson att $att --argjson seed $SEED --argjson to "${TIMEOUT:-900}" --argjson bits $BITS \
     --arg start "$(date -u +%Y-%m-%dT%H:%M:%S.%NZ)" --arg host "$(hostname)" \
     '{receipt:"START", label:$label, t:$t, factor_base:$fb, oracle:$or, max_trials:$mt, aux_seed:$aux, binary_sha256:$sha,
       config_sha256:$cfg, attempt:$att, seed:$seed, timeout_s:$to, bits:$bits, started_utc:$start, host:$host}' > "$raw/START"
  t0=$(date +%s.%N)
  RAYON_NUM_THREADS=1 timeout "${TIMEOUT:-900}" "$BIN" bench --bits $BITS --family generic --seed $SEED --repeats 1 --targets walk \
        --factor-base "$3" --oracle "$4" --max-trials "$5" --rho-runs 0 --json --solver-budget-seconds "${TIMEOUT:-900}" \
        > "$raw/bench.json" 2> "$raw/bench.stderr"; ec=$?
  t1=$(date +%s.%N)
  rawsha=$(sha256sum "$raw/bench.json" | cut -d' ' -f1)
  res=$(jq -c . "$raw/bench.json" 2>/dev/null); [ -z "$res" ] && res=null
  (
  flock 9
  jq -cn --arg label "$1" --argjson t "$2" --arg fb "$3" --arg or "$4" --argjson mt "$5" --arg aux "${6:-}" --argjson ec $ec \
     --arg wall "$(echo "$t1 - $t0" | bc)" --arg sha "$sha" --arg cfg "$cfg" --argjson att $att --argjson seed $SEED \
     --argjson to "${TIMEOUT:-900}" --argjson bits $BITS --arg raw "$(basename "$OUT").raw/$(basename "$raw")" \
     --arg rawsha "$rawsha" --argjson r "$res" '
    ($r.rows[0].decomposition // {}) as $d | ($d.cost.native // {}) as $n |
    (if ($label | test("grid")) then ($n.pkm_grid_fp_mults_uncharged | type) == "number"
     elif ($label | test("resgcd")) then (($n.pkm_resgcd_tree_fp_mults | type) == "number" and ($n.pkm_resgcd_gcd_fp_mults | type) == "number")
     else true end) as $arm |
    ($r != null and $r.instance != null and ($d.targets_tried | type) == "number" and $d.targets_tried >= 1
     and ($d.relations_found | type) == "number" and ($d.solver.ops | type) == "number" and $arm
     and ($r.rows[0].exhausted != true or $d.targets_tried == $mt)) as $wf |
    (if $ec == 124 or (($n.solver_budget_exceeded // 0) > 0) then "censored"
     elif $wf and ($ec == 0 or ($ec == 1 and $r.status == "incomplete" and $r.rows[0].exhausted == true))
       then "measured" else "error" end) as $disp |
    {label:$label, m:3, t:$t, factor_base:$fb, oracle:$or, exit_code:$ec, wall_s:($wall|tonumber), binary_sha256:$sha,
     config_sha256:$cfg, attempt:$att, disposition:$disp, well_formed:$wf, seed:$seed, max_trials:$mt, timeout_s:$to, bits:$bits,
     aux_seed:$aux, bench_status:$r.status, exhausted:$r.rows[0].exhausted, raw:$raw, raw_json_sha256:$rawsha,
     instance:$r.instance, skipped:$r.configurations_skipped, abscissae:$r.rows[0].factor_base.abscissae,
     solver:$d.solver.name, solver_ops:$d.solver.ops, solver_calls:$d.solver.calls,
     trials:$d.targets_tried, relations:$d.relations_found, native:$d.cost.native}' >> "$OUT"
  ) 9>>"$OUT.lock"
  printf '{"receipt":"END","exit_code":%s,"raw_json_sha256":"%s","ended_utc":"%s"}\n' $ec "$rawsha" "$(date -u +%Y-%m-%dT%H:%M:%S.%NZ)" > "$raw/END"
}
first_aux() {
  for a in $(seq 0 20); do
    n=$("$BIN" bench --bits $BITS --family generic --seed $SEED --repeats 1 --targets walk --factor-base "prime-isogeny:t=$1,seed=$a,aux=ordinary" \
        --oracle subtract --max-trials 1 --rho-runs 0 --json 2>/dev/null | jq '.rows[0].factor_base.abscissae // empty')
    [ -n "$n" ] && { echo $a; return; }
  done
}
for t in ${TS:-3 4 5 6 7 8}; do
  a=$(first_aux $t); [ -z "$a" ] && { echo "{\"m\":3,\"t\":$t,\"error\":\"no aux seed builds\"}" >> "$OUT"; continue; }
  C="prime-isogeny:t=$t,seed=$a,aux=ordinary"
  nt=50; [ $t -ge 9 ] && nt=20; [ $t -ge 11 ] && nt=10; [ -n "${NT:-}" ] && nt=$NT
  run m3-resgcd      $t "$C" "pkm-semaev:m=3,engine=resgcd" $nt $a
  [ -n "${HALF:-}" ] && run m3-resgcd-half $t "$C" "pkm-semaev:m=3,engine=resgcd,gcd=half" $nt $a
  [ -n "${NTT:-}" ] && run m3-resgcd-ntt $t "$C" "pkm-semaev:m=3,engine=resgcd,mul=ntt" $nt $a
  [ -n "${NTT:-}" ] && run m3-resgcd-half-ntt $t "$C" "pkm-semaev:m=3,engine=resgcd,gcd=half,mul=ntt" $nt $a
  run m3-grid        $t "$C" "pkm-semaev:m=3,engine=exhaustive" $nt $a
  [ -z "${NOF4:-}" ] && [ $t -le 5 ] && run m3-f4-chain $t "$C" "pkm-semaev:m=3,engine=f4,degree=8,mode=chain" $([ $t -le 4 ] && echo 50 || echo 5) $a
done
