#!/bin/sh
# Per-prime tallies from the raw census rows, to compare with the table in REPORT_CHI18.md (jq only).
# Usage: sh per_prime_recheck.sh <path to research/g3_affine_isogeny_points_20261202>
ST=${1:?study dir}
jq -r '[.p, ([.kernels[].label]|map(select(.=="jac"))|length), ([.kernels[].label]|map(select(.=="twist"))|length),
        ([.kernels[].label]|map(select(.=="degenerate"))|length), (([.kernels[].label]|index("jac"))!=null),
        (([.kernels[].label]|all(.=="jac" or .=="twist")) and (.kernels[0].label==.kernels[1].label)),
        ([.kernels[].label]|all(.=="jac" or .=="twist"))]|@tsv' "$ST/data/census_main.jsonl" |
awk -F'\t' '{p=$1; jac[p]+=$2; tw[p]+=$3; dg[p]+=$4; one[p]+=($5=="true"); agree[p]+=($6=="true"); both[p]+=($7=="true"); n[p]++}
 END{for(p in n) printf("p=%s curves=%d jac=%d twist=%d degenerate=%d at_least_one=%d agree=%d/%d\n",p,n[p],jac[p],tw[p],dg[p],one[p],agree[p],both[p])}' | sort -t= -k2 -n
