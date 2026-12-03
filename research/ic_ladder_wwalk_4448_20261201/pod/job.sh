# Pod start command (bash). Needs env DROP_TOKEN and SERVE_B64 (base64 of serve.py).
set -u
mkdir -p /work/pub; echo "boot $(date -u +%FT%TZ)" > /work/pub/status.txt
apt-get update -qq >/dev/null 2>&1; apt-get install -y -qq nodejs jq util-linux python3 >/dev/null 2>&1
echo "$SERVE_B64" | base64 -d > /work/serve.py; python3 /work/serve.py & echo "serving $(date -u +%FT%TZ)" >> /work/pub/status.txt
while [ ! -f /work/up/src.tgz ] || [ ! -f /work/up/src.sha256 ]; do sleep 5; done
cd /work; sha256sum -c <(sed 's#  .*#  /work/up/src.tgz#' /work/up/src.sha256) >> /work/pub/status.txt 2>&1 || { echo SHA_FAIL >> /work/pub/status.txt; sleep infinity; }
mkdir -p tree && tar xzf up/src.tgz -C tree
bash tree/research/ic_ladder_wwalk_ksum_20261115/pod/build.sh /work/up/src.tgz /work > /work/pub/build.txt 2>&1; echo "build exit $?" >> /work/pub/status.txt
( while true; do sleep 600; cp /work/out/runlog.tsv /work/pub/ 2>/dev/null; tail -2 /work/out/test/P44.log /work/out/test/P48.log > /work/pub/tail.txt 2>/dev/null; done ) &
bash tree/research/ic_ladder_wwalk_4448_20261201/pod/run4448.sh /work/tree /work > /work/pub/run.txt 2>&1; echo "run exit $?" >> /work/pub/status.txt
cp /work/bin/BINARY.sha256 /work/bin/rustc.txt /work/out/ 2>/dev/null; tar czf /work/pub/results.tgz -C /work out; sha256sum /work/pub/results.tgz > /work/pub/results.sha256
echo "DONE $(date -u +%FT%TZ)" >> /work/pub/status.txt; sleep infinity
