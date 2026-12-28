#!/usr/bin/env bash
# Writes the frozen claim specs (one session per curve). Thin orchestration only.
# Usage: bash research/ecbench_orbit_rootfind_unified_20261225/make_specs.sh
set -euo pipefail
ROOT="$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"
OUT="$ROOT/research/ecbench_orbit_rootfind_unified_20261225/specs"
mkdir -p "$OUT"
# a n columns targets rounds target_seed   (columns: the per-curve choice of
# research/ecbench_generator_orbit_20261022/make_specs.sh, not retuned)
PANEL="0 13 1 32 4 202612251001
1 17 1 32 4 202612251003
0 19 2 32 4 202612251005
0 23 3 32 4 202612251007
1 29 1 64 4 202612251009"
ic() { # name role oracle fb targets
  jq -n --arg name "$1" --arg role "$2" --arg or "$3" --arg fb "$4" --arg tg "$5" \
    '{name:$name, role:$role, method:{id:"ic.pipeline_full", params:{factor_base:$fb, oracle:$or, max_trials:"1000000000", targets:$tg}}}'
}
while read -r a n c t rounds seed; do
  orbit="compact-orbit-scan:columns=$c,raw_x_cap=100000000,generator_orbit=1"
  arms=$(jq -n \
    --argjson b "$(ic "ic-gen-layout-m2-c$c" baseline "mitm-frobenius-layout-counted:m=2" "$orbit" stride-generator)" \
    --argjson u "$(ic "ic-gen-layout-m3-c$c" candidate "mitm-frobenius-layout-counted:m=3" "$orbit" stride-generator)" '[
    {name:"rho-frob", role:"reference", method:{id:"rho.signed_frobenius_full"}},
    $b, $u,
    {name:"rho-frob-aa", role:"control", method:{id:"rho.signed_frobenius_full"}}]')
  jq -n --argjson arms "$arms" --argjson a "$a" --argjson n "$n" --argjson seed "$seed" \
        --argjson t "$t" --argjson rounds "$rounds" '{
    schema:"ecbench.spec/v2",
    curve_policy:{mode:"diagnostic", off_panel_reason:"engineering comparison of two oracles of one pipeline on the generator-orbit study curves and column counts (research/ecbench_generator_orbit_20261022), not the phased panel"},
    label:"Orbit-layout table with the batched m = 3 root-finding scan, fully priced, vs the m = 2 orbit IC and rho: Koblitz a=\($a) n=\($n)",
    description:"Frozen in research/ecbench_orbit_rootfind_unified_20261225/PROTOCOL.md before its data. Both IC arms are *_full methods on the generator-orbit base; they differ in the oracle id only (m=2 against m=3). Engineering; no security claim.",
    workloads:{curves:[{kind:"koblitz", a:$a, n:$n}], targets_per_curve:$t, target_seed:$seed, target_kind:"public"},
    arms:$arms,
    measurement:{rounds:$rounds, warmup:1, order:"alternate", seed:($seed + 1000), isolation_required:"L0", timeout_seconds:3600}}' \
    > "$OUT/claim-koblitz-unified-a$a-n$n.json"
  echo "$OUT/claim-koblitz-unified-a$a-n$n.json"
done <<<"$PANEL"
