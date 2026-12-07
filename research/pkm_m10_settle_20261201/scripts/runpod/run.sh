#!/bin/bash
# Pod driver for the pkm_m10_settle_20261201 amendment (new host): m=10 N=12 I4 c=7 then c=8, draws r0,r1.
# Everything is written under /work/pub, which is served read-only on port 8000.
set -u
W=/work; P=$W/pub; mkdir -p $P
exec > >(tee -a $P/driver.log) 2>&1
T0=$(date +%s)
DEADLINE=$((T0 + ${BUDGET_S:-19800}))   # 5.5 h after start: no new heavy job may run past this
st(){ echo "$(date -u +%FT%TZ) $*" | tee -a $P/status.txt; }
st "start host=$(hostname) nproc=$(nproc) mem_kB=$(awk '/MemTotal/{print $2}' /proc/meminfo)"
{ lscpu; free -b; cat /etc/os-release; } > $P/host.txt 2>&1
command -v python3 >/dev/null || { apt-get update -qq && apt-get install -y -qq python3 >/dev/null; }
cd $P && (python3 -m http.server 8000 --bind 0.0.0.0 >/dev/null 2>&1 &) ; cd $W
export DEBIAN_FRONTEND=noninteractive
apt-get update -qq && apt-get install -y -qq build-essential autoconf automake libtool git ca-certificates libgmp-dev libmpfr-dev \
  libflint-dev msolve singular python3 > $P/apt.log 2>&1 || { st "FAIL apt"; }
dpkg -l msolve singular libflint-dev gcc | tail -4 > $P/pkgs.txt
st "apt done"
# ---- build I4: upstream msolve v0.6.5 (5e72b9d9) + 9-line trunc patch
git clone -q https://github.com/algebraic-solving/msolve.git $W/msolve-src && cd $W/msolve-src && \
  git checkout -q 5e72b9d99eaea55fe87eb8ac945ec9e914a69327 && git log -1 --format=%H > $P/msolve_commit.txt && \
  patch src/neogb/f4.c < $W/msolve-0.6.5-trunc.patch > $P/patch.log 2>&1 && \
  ./autogen.sh > $P/autogen.log 2>&1 && ./configure --prefix=$W/inst 'CFLAGS=-O2 -march=x86-64-v2' > $P/configure.log 2>&1 && \
  make -j"$(nproc)" > $P/make.log 2>&1 && make install > $P/install.log 2>&1 || { st "FAIL build"; }
cd $W
BIN=$W/inst/bin/msolve
sha256sum $BIN /usr/bin/msolve > $P/binaries.sha256
st "build done $(cut -c1-16 $P/binaries.sha256 | tr '\n' ' ')"
# ---- regenerate systems with the unchanged generator and seeds; check against recorded hashes
python3 -I $W/gen_n12.py $W/systems > $P/gen.txt 2>&1
cp $W/L_p2013265921_m8_N8_s1k0_r0.ms $W/systems/
(cd $W/systems && sha256sum -c $W/expected.sha256) > $P/systems_check.txt 2>&1 && HOK=1 || HOK=0
cp $W/systems/*.ms $W/systems/*.json $P/ 2>/dev/null
st "systems hash check ok=$HOK"
[ $HOK = 1 ] || { st "ABORT hash mismatch"; touch $P/DONE; sleep infinity; }
# ---- selftest: patched binary with env unset vs apt msolve on m=8 N=8 r0
S8=$W/systems/L_p2013265921_m8_N8_s1k0_r0.ms
$BIN -t 3 -v 2 -g 2 -f $S8 -o $P/selftest_pat.out > $P/selftest_pat.log 2>&1
/usr/bin/msolve -t 3 -v 2 -g 2 -f $S8 -o $P/selftest_apt.out > $P/selftest_apt.log 2>&1
if cmp -s $P/selftest_pat.out $P/selftest_apt.out; then SELF=SAME; else SELF=DIFF; fi
sha256sum $P/selftest_pat.out $P/selftest_apt.out >> $P/binaries.sha256
st "selftest $SELF"
# memory sampler (container cgroup + msolve RSS) every 30 s
( while true; do echo "$(date -u +%T) cg=$(cat /sys/fs/cgroup/memory.current 2>/dev/null) max=$(cat /sys/fs/cgroup/memory.max 2>/dev/null) rss_kB=$(ps -C msolve -o rss= | awk '{s+=$1}END{print s+0}')" >> $P/mem.txt; sleep 30; done ) &
# ---- heavy runs, one at a time
MEMB=$(( $(awk '/MemTotal/{print $2}' /proc/meminfo) * 1024 ))
AS=${AS_CAP:-$(( MEMB - 6000000000 ))}
TH=${THREADS:-$(nproc)}
runcell(){ # S c -> sets RC_CONST (True/False/NA)
  local S=$1 c=$2 tag=$1.c$2 now rem wall
  now=$(date +%s); rem=$((DEADLINE - now)); wall=$(( rem < 10800 ? rem : 10800 ))
  RC_CONST=NA
  if [ $wall -lt 600 ]; then st "skip $tag (budget)"; echo "{\"cell\":\"$tag\",\"status\":\"skipped_budget\"}" >> $P/results.jsonl; return; fi
  st "start $tag AS=$AS wall=$wall T=$TH"
  ( cd $P && MSOLVE_TRUNC_DEG=$c python3 $W/cap.py $AS $wall $tag.log $tag.res.json -- $BIN -t $TH -v 2 -g 2 \
      -f $W/systems/$S.ms -o $tag.out > /dev/null 2>&1 < /dev/null )
  local stop; stop=$(python3 -c "import json;print(json.load(open('$P/$tag.res.json'))['stop'])")
  if [ "$stop" != "None" ]; then
    echo "{\"cell\":\"$tag\",\"status\":\"msolve_censored\",\"stop\":\"$stop\"}" >> $P/results.jsonl
    st "end $tag censored $stop"; return; fi
  python3 $W/i4tool.py summary $W/systems/$S.ms $P/$tag.out $c > $P/$tag.summary.json 2> $P/$tag.summary.err
  RC_CONST=$(python3 -c "import json;print(json.load(open('$P/$tag.summary.json'))['constant_in_basis'])")
  python3 - "$P/$tag" <<'EOF' >> $P/results.jsonl
import json, sys
t = sys.argv[1]
s = json.load(open(t + ".summary.json")); r = json.load(open(t + ".res.json"))
s.update(cell=t.rsplit("/", 1)[1], status="ok", msolve_wall_s=r["wall_s"], msolve_rss_kB=r["ru_maxrss_kB"])
print(json.dumps(s))
EOF
  sha256sum $P/$tag.out >> $P/outputs.sha256
  st "end $tag const=$RC_CONST"
}
CERT=""
for r in r0 r1; do
  S=L_p2013265921_m10_N12_s1k2_$r
  runcell $S 7
  if [ "$RC_CONST" = "False" ]; then CERT="$CERT $S:7"; runcell $S 8; [ "$RC_CONST" = "False" ] && CERT="$CERT $S:8"; fi
done
# ---- Singular certificates for c-cells that ended without 1 (L = c+1), time permitting
for x in $CERT; do
  S=${x%%:*}; c=${x##*:}; tag=$S.c$c
  now=$(date +%s); rem=$((DEADLINE + 1800 - now)); [ $rem -lt 600 ] && { st "skip cert $tag"; continue; }
  kept=$(python3 -c "import json;print(json.load(open('$P/$tag.summary.json'))['pairs']['kept'])")
  if [ "$kept" -le 300000 ]; then K=0; else K=5000; fi
  st "cert $tag kept=$kept K=$K"
  ( cd $P && python3 $W/i4tool.py singular $W/systems/$S.ms $tag.out $c $W/$tag.sing $tag.singres.txt $K 20261201 > $tag.singmeta.json && \
    python3 $W/cap.py 30e9 $(( rem < 7200 ? rem : 7200 )) $tag.sing.log $tag.sing.res.json -- Singular -q $W/$tag.sing > /dev/null 2>&1 < /dev/null )
  st "cert $tag done: $(tr '\n' ';' < $P/$tag.singres.txt 2>/dev/null)"
done
for f in $P/*.out; do gzip -kf "$f"; done
(cd $P && sha256sum *.out.gz > outputs_gz.sha256)
st "ALL DONE"
touch $P/DONE
sleep infinity
