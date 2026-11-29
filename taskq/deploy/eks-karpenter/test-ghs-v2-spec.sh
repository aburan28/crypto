#!/usr/bin/env bash
# Static route qualification only; does not execute or time a solver.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
spec="$here/specs/ghs-v2-q223-l2.json"
check='.
  | .schema=="ecbench.spec/v1"
  and .measurement=={isolation_required:"L2",order:"alternate",rounds:6,seed:1,timeout_seconds:120,warmup:1}
  and .workloads=={curves:[{kind:"ghs_plane_quartic_search",q:223,seed:1}],target_kind:"public",target_seed:1,targets_per_curve:1}
  and (.arms|length)==2
  and ([.arms[].role]|sort)==["control","reference"]
  and (.arms[0].method==.arms[1].method)
  and .arms[0].method=={id:"rho.ghs_plane_strong_v2",params:{batch_width:"8",dp_bits:"auto",field_kernel:"mul5",max_steps:"auto",partitions:"32",reuse_setup_table:"true"}}'
jq -e "$check" "$spec" >/dev/null
tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT
jq '.arms[1].method.params.batch_width="4"' "$spec" > "$tmp"
if jq -e "$check" "$tmp" >/dev/null; then
  echo 'mismatched GHS V2 A/A control was accepted' >&2
  exit 1
fi
echo 'GHS V2 route spec: frozen q=223 L2 reference/control pair accepted; mismatched control rejected'
