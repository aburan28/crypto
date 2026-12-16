#!/bin/bash
# Thin orchestration of frozen arguments; Rust enforces resources, no clocks.
set -euo pipefail
study=research/relation_native_symbolic_inventory_20261215
target=/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2
mkdir "$study/native-stage-v2"
sha256sum -c "$study/NATIVE_BUILD_SOURCE_V2.sha256" > "$study/native-stage-v2/source-before.txt"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for name in interface thin; do
  taskset -c 0 "$target/native-monitor" "$target" "$study/native-stage-v2/$name" "$study/native-commands-v2/$name.nul"
  test "$(cat "$study/native-stage-v2/$name/build.exit")" -eq 0
done
# Archive inspection is metadata checking, not a numerical proof substitute.
python3 - <<'PY'
from pathlib import Path
import hashlib,json,subprocess
s=Path('research/relation_native_symbolic_inventory_20261215')
j=json.loads((s/'GNU_ADMISSION_V2.json').read_text())
assert subprocess.check_output(['ar','t',j['interface']],text=True).splitlines()==['lib.rmeta']
p=subprocess.Popen(['ar','p',j['interface'],'lib.rmeta'],stdout=subprocess.PIPE)
h=hashlib.sha256()
for b in iter(lambda:p.stdout.read(1048576),b''):h.update(b)
assert p.wait()==0 and h.hexdigest()==j['full_metadata_sha256']
names=subprocess.check_output(['ar','t',j['thin_archive']],text=True).splitlines()
expected=[r['path']for r in json.loads((s/'ROOT_CODEGEN_PRECHECK_V2.json').read_text())['files']if r['path'].endswith('.rcgu.o')]
assert len(names)==256 and names==expected
(s/'native-stage-v2/ARCHIVE_VERIFICATION.json').open('x').write(json.dumps({'metadata_member_exact':True,'all256_genuine_object_members_exact':True,'ordinary_rustc_archive_failure_retained':True})+'\n')
PY
for name in native-original native-pairgraph native-heap native-lazy worker-tree worker-tree-unit worker-heap worker-heap-unit worker-lazy worker-lazy-unit census; do
  sha256sum -c "$study/NATIVE_BUILD_SOURCE_V2.sha256" > "$study/native-stage-v2/$name-pre.txt"
  taskset -c 0 "$target/native-monitor" "$target" "$study/native-stage-v2/$name" "$study/native-commands-v2/$name.nul"
  test "$(cat "$study/native-stage-v2/$name/build.exit")" -eq 0
done
sha256sum -c "$study/NATIVE_BUILD_SOURCE_V2.sha256" > "$study/native-stage-v2/source-after.txt"
