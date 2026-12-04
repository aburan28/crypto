#!/usr/bin/env bash
# Drive the P-384 relation collection on a RunPod CPU pod through the REST v2 API (pod create,
# exec, action, delete). No SSH: files go up through exec in base64 chunks and come back over the
# pod's HTTP port (python3 -m http.server on 8000, reached at https://<pod>-8000.proxy.runpod.net).
# The API key is injected by the session's network proxy; the bearer below is a placeholder.
#
#   pod.sh create NAME [VCPU] [FLAVOR]  create a CPU pod (default cpu5c, ubuntu 24.04), print its id
#   pod.sh wait ID                     wait until exec answers
#   pod.sh setup ID                    apt gcc/libgmp-dev/python3, upload sieve.c, build -O3 -march=native
#   pod.sh run ID TAG NW ARGS...       start NW sieve workers (seed 20261203, worker = TAG*1000 + w) in the background
#   pod.sh status ID TAG               relation counts and the latest stats lines
#   pod.sh x ID 'shell command'        run one command (25 s limit)
#   pod.sh la ID                       upload la.c and build it with OpenMP (after setup)
#   pod.sh gather ID SRC TAG           on pod ID, copy runTAG/rel.* of pod SRC over HTTP into all/ (background)
#   pod.sh fetch ID PATH OUT           download a file from the pod's /root/clgrp over HTTP
#   pod.sh stop ID | delete ID         stop or delete the pod
set -euo pipefail
API=https://api.runpod.io/v2
H=(-H "Authorization: Bearer proxy-injected" -H "Content-Type: application/json")
here=$(cd "$(dirname "$0")" && pwd)

x() {  # x ID CMD -> prints stdout, stderr to stderr, returns exit code
  local out
  out=$(curl -sS -X POST "$API/pods/$1/exec" "${H[@]}" \
        -d "$(jq -cn --arg c "$2" '{command:["sh","-c",$c],timeoutSeconds:25}')")
  printf '%s' "$out" | jq -r '.stdout // empty'
  printf '%s' "$out" | jq -r '.stderr // empty' >&2
  local ec; ec=$(printf '%s' "$out" | jq -r '.exitCode // "null"')
  if [ "$ec" = null ]; then printf '%s\n' "$out" | head -c 400 >&2; echo >&2; return 3; fi
  return "$ec"
}

up() {  # up ID LOCAL REMOTE: numbered base64 chunks, each retried, then a sha256 check
  local id=$1 f=$2 r=$3 i=0 want got
  x "$id" "rm -rf $r.parts && mkdir -p $r.parts"
  while read -r chunk; do
    local n; n=$(printf '%05d' $i)
    for t in 1 2 3 4 5; do x "$id" "printf %s '$chunk' > $r.parts/$n && echo ok" | grep -q ok && break; sleep 2; done
    i=$((i + 1))
  done < <(base64 -w0 "$f" | fold -w 3500; echo)
  want=$(sha256sum "$f" | cut -d' ' -f1)
  got=$(x "$id" "cat $r.parts/* | base64 -d > $r && sha256sum $r | cut -d' ' -f1")
  [ "$want" = "$got" ] || { echo "upload of $f failed: $got != $want" >&2; return 1; }
  echo "uploaded $f sha256 $want"
}

case "${1:-}" in
  create)
    curl -sS -X POST "$API/pods" "${H[@]}" -d "$(jq -cn --arg n "$2" --argjson v "${3:-32}" --arg f "${4:-cpu5c}" \
      '{name:$n,image:"ubuntu:24.04",cpu:{id:$f,vcpuCount:$v},disk:100,ports:["8000/http"],
        cmd:["sleep","infinity"],env:{CLGRP:"nist-p384"}}')" | jq -r '.id // .' ;;
  wait)
    for i in $(seq 1 120); do
      if x "$2" 'echo up' 2>/dev/null | grep -q up; then echo ready; exit 0; fi
      sleep 10
    done; echo "pod $2 not ready" >&2; exit 1 ;;
  setup)
    id=$2
    x "$id" 'mkdir -p /root/clgrp && (DEBIAN_FRONTEND=noninteractive apt-get update -qq && DEBIAN_FRONTEND=noninteractive apt-get install -y -qq gcc libgmp-dev python3 >/root/clgrp/apt.log 2>&1; echo done > /root/clgrp/apt.done) >/dev/null 2>&1 &'
    for i in $(seq 1 60); do x "$id" 'cat /root/clgrp/apt.done 2>/dev/null' | grep -q done && break; sleep 5; done
    up "$id" "$here/sieve.c" /root/clgrp/sieve.c
    x "$id" 'cd /root/clgrp && gcc -O3 -march=native -o sieve sieve.c -lgmp -lm && nproc && grep -m1 "model name" /proc/cpuinfo && (grep -q ":1F40 .* 0A " /proc/net/tcp /proc/net/tcp6 2>/dev/null || (cd /root/clgrp && setsid nohup python3 -m http.server 8000 >/dev/null 2>&1 &)) && echo built'
    echo "local: $(sha256sum "$here/sieve.c")" ;;
  run)
    id=$2 tag=$3 nw=$4; shift 4
    x "$id" "cd /root/clgrp && mkdir -p run$tag && for w in \$(seq 0 $((nw - 1))); do W=\$(( $tag * 1000 + w )); nohup ./sieve $* --seed 20261203 --worker \$W --out run$tag/rel.\$W --stats run$tag/stats.jsonl > run$tag/log.\$W 2>&1 & done; sleep 1; ls run$tag | wc -l" ;;
  status)
    x "$2" "cd /root/clgrp/run$3 && echo files \$(ls rel.* 2>/dev/null | wc -l) && cat rel.* | awk '{n++; if (\$NF==1) f++} END {print n+0, \"relations,\", f+0, \"full\"}' && tail -qn1 log.* | head -4 && uptime" ;;
  x) x "$2" "$3" ;;
  la)
    up "$2" "$here/la.c" /root/clgrp/la.c
    x "$2" 'cd /root/clgrp && (dpkg -s libgomp1 >/dev/null 2>&1 || true) && gcc -O3 -march=native -fopenmp -o la la.c -lgmp -lm && echo built la' ;;
  gather)
    x "$2" "mkdir -p /root/clgrp/all && cd /root/clgrp/all && (for f in \$(curl -sf https://$3-8000.proxy.runpod.net/run$4/ | grep -o 'rel\\.[0-9]*' | sort -u); do curl -sf -o \$f.part https://$3-8000.proxy.runpod.net/run$4/\$f && mv \$f.part \$f; done; echo done > gather.$3.done) > gather.$3.log 2>&1 &" ;;
  fetch)
    curl -sS -f -o "$4" "https://$2-8000.proxy.runpod.net/$3" && ls -la "$4" ;;
  stop) curl -sS -X POST "$API/pods/$2/action" "${H[@]}" -d '{"action":"stop"}' | head -c 300; echo ;;
  delete) curl -sS -X DELETE "$API/pods/$2" "${H[@]}" | head -c 300; echo ;;
  *) sed -n '2,16p' "$0"; exit 2 ;;
esac
