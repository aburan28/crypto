#!/usr/bin/env bash
# m = 3 companion to sweep_t_engines.sh: per-call cost of resgcd, grid and F4 (chain) against t.
# usage: [TS="3 4 ..."] [HALF=1] [NTT=1] [NOF4=1] [ONLY="label|label"] [TIMEOUT=900] [NT=trials] [BITS=16] sweep_t_engines_m3.sh BIN OUT.jsonl   (HALF=1 adds engine=resgcd,gcd=half)
set -u
BIN=$1; OUT=$2; SEED=20261400; BITS=${BITS:-16}
# Resume admission: a call is skipped only when OUT already holds a row with the
# same config_sha256 (binary hash, label, t, factor base, oracle, trials, seed,
# timeout, bits) and disposition "measured". Censored or failed rows are kept
# and never count as done; a rerun appends a new row with the next attempt
# number (append-only, nothing is overwritten). Rows written before this rule
# have no config_sha256 and therefore never satisfy it.
# Dispositions: measured  = exit 0, or exit 1 with status "incomplete" and the
#                           trial budget exhausted (expected: --max-trials stops
#                           before a logarithm is recovered, so `ic` exits 1);
#               censored  = timeout (124) or solver budget exceeded;
#               error     = anything else (including unparsable output).
# Raw bench JSON and stderr are kept beside OUT in OUT.raw/.
run() { # label t fb oracle max_trials aux_seed
  local t0 t1 res ec cfg att disp raw sha
  if [ -n "${ONLY:-}" ] && ! [[ "$1" =~ ^(${ONLY})$ ]]; then return 0; fi
  sha=$(sha256sum "$BIN" | cut -d' ' -f1)
  cfg=$(printf '%s\n' "$sha" "$1" "$2" "$3" "$4" "$5" "$SEED" "${TIMEOUT:-900}" "$BITS" | sha256sum | cut -d' ' -f1)
  att=1
  if [ -f "$OUT" ]; then
    if jq -e --arg c "$cfg" 'select(.config_sha256==$c and .disposition=="measured")' "$OUT" 2>/dev/null | grep -q .; then return 0; fi
    att=$(( $(jq -c --arg c "$cfg" 'select(.config_sha256==$c)' "$OUT" 2>/dev/null | wc -l) + 1 ))
  fi
  raw="$OUT.raw/$1_t$2_${cfg:0:12}_a$att"; mkdir -p "$OUT.raw"
  t0=$(date +%s.%N)
  RAYON_NUM_THREADS=1 timeout "${TIMEOUT:-900}" "$BIN" bench --bits $BITS --family generic --seed $SEED --repeats 1 --targets walk \
        --factor-base "$3" --oracle "$4" --max-trials "$5" --rho-runs 0 --json --solver-budget-seconds "${TIMEOUT:-900}" \
        > "$raw.json" 2> "$raw.stderr"; ec=$?
  t1=$(date +%s.%N)
  res=$(jq -c . "$raw.json" 2>/dev/null); [ -z "$res" ] && res=null
  jq -cn --arg label "$1" --argjson t "$2" --arg fb "$3" --arg or "$4" --argjson mt "$5" --arg aux "${6:-}" --argjson ec $ec \
     --arg wall "$(echo "$t1 - $t0" | bc)" --arg sha "$sha" --arg cfg "$cfg" --argjson att $att --argjson seed $SEED \
     --argjson to "${TIMEOUT:-900}" --argjson bits $BITS --arg raw "$(basename "$OUT").raw/$(basename "$raw")" --argjson r "$res" '
    ($r.rows[0].decomposition // {}) as $d |
    (if $ec == 124 or (($d.cost.native.solver_budget_exceeded // 0) > 0) then "censored"
     elif $d.targets_tried != null and ($ec == 0 or ($ec == 1 and $r.status == "incomplete" and $r.rows[0].exhausted == true))
       then "measured" else "error" end) as $disp |
    {label:$label, m:3, t:$t, factor_base:$fb, oracle:$or, exit_code:$ec, wall_s:($wall|tonumber), binary_sha256:$sha,
     config_sha256:$cfg, attempt:$att, disposition:$disp, seed:$seed, max_trials:$mt, timeout_s:$to, bits:$bits, aux_seed:$aux,
     bench_status:$r.status, exhausted:$r.rows[0].exhausted, raw:$raw,
     instance:$r.instance, skipped:$r.configurations_skipped, abscissae:$r.rows[0].factor_base.abscissae,
     solver:$d.solver.name, solver_ops:$d.solver.ops, solver_calls:$d.solver.calls,
     trials:$d.targets_tried, relations:$d.relations_found, native:$d.cost.native}' >> "$OUT"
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
