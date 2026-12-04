#!/usr/bin/env bash
# Negative controls for `nistcm verify`: each case corrupts one recorded value in a scratch copy of
# outputs/ (with the class-group run logs) and must be rejected for the stated reason; the untouched copy must be accepted.
# Usage: native/negative_controls.sh [scratch-dir]   (run from the study directory; needs jq, bc)
set -u
S=${1:-$(mktemp -d)}
BIN=./native/target/release/nistcm
pass=0; fail=0
case_() {  # name, expected-substring, edit-command (run inside the copied outputs/)
  rm -rf "$S/$1"; mkdir -p "$S/$1/logs"; cp -r outputs "$S/$1/"; cp logs/native_classgroup_*.jsonl "$S/$1/logs/"
  ( cd "$S/$1/outputs" && eval "$3" )
  if $BIN verify "$S/$1" > "$S/$1.log" 2>&1; then got="ACCEPTED"; else got=$(grep -m1 -o "FAILED.*" "$S/$1.log"); fi
  if [[ "$got" == *"$2"* ]]; then pass=$((pass+1)); r=ok; else fail=$((fail+1)); r=UNEXPECTED; fi
  printf '%-16s expected %-28s got %-50s %s\n' "$1" "'$2'" "'$got'" "$r"
}
K=$(grep -o '"k":[0-9]*' outputs/embedding.json | sed -n 3p | cut -d: -f2)
N=$(grep -o '"n": *[0-9]*' outputs/params.json | sed -n 3p | sed 's/.*: *//')
NM1=$(echo "$N - 1" | BC_LINE_LENGTH=0 bc)
case_ untouched     "ACCEPTED"                      'true'
case_ end_floor     "galois pattern l=3"            'jq ".[\"P-224\"].f_E = 3" cm_structure.json > x && mv x cm_structure.json'
case_ dk_flip       "D_K / f_pi"                    "sed -i 's/\"D_K\":-455213823400003756884736869668539463648899917731097708475249543966132856781915/\"D_K\":-455213823400003756884736869668539463648899917731097708475249543966132856781911/' cm_structure.json"
case_ kron_flip     "kronecker mismatch at 13"      'jq ".[\"P-384\"].kronecker_D_K[5][1] = -.[\"P-384\"].kronecker_D_K[5][1]" cm_structure.json > x && mv x cm_structure.json'
case_ galois_flip   "galois pattern l=11"           'jq ".[\"P-521\"].galois_mod_l[4].phi_observed = [1,1,1,1,1,1,1,1]" cm_structure.json > x && mv x cm_structure.json'
case_ lenstra_flip  "lenstra k=2"                   'jq ".[\"P-192\"].lenstra_g[1] = 3" cm_structure.json > x && mv x cm_structure.json'
case_ redei_flip    "genus / Redei"                 'jq ".[\"P-384\"].genus.four_rank_redei = 1" cm_structure.json > x && mv x cm_structure.json'
case_ emb_k_n_minus_1 "k not minimal"               "sed -i 's/\"k\":$K,/\"k\":$NM1,/' embedding.json"
case_ cert_drop     "missing certificate"           'jq "del(.[\"46523541035814968339936406074986559003387\"])" certs/P-256.json > x && mv x certs/P-256.json'
# class-group certificate (exact-digit sed edits: jq arithmetic would round these integers to doubles)
case_ cg_h_flip      "h or cyc differ"               "sed -i 's/\"h_grh\":351851589786687185802933132578880/\"h_grh\":351851589786687185802933132578881/' classgroup_certificates.json"
case_ cg_order_flip  "f^order != 1"                  "sed -i 's/\"order\":10995362180833974556341660393090/\"order\":2199072436166794911268332078618/' classgroup_certificates.json"
# 2-Sylow certificate: P-384's order-8 generator claimed to have order 16; P-521's 4-rank claimed to be 0
case_ ts_order_flip  "(a) order is not exact"        "sed -i 's/\"order\":8,\"genus_vector\":\[1,1,0\]/\"order\":16,\"genus_vector\":[1,1,0]/' two_sylow.json"
case_ ts_rank_flip   "2^k-ranks differ"              "sed -i 's/\"ranks_2k\":\[5,1\]/\"ranks_2k\":[5]/' two_sylow.json"
echo "negative controls: $pass as expected, $fail unexpected"
[ "$fail" -eq 0 ]
