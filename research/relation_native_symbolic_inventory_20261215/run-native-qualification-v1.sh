#!/bin/bash
set -euo pipefail
study=research/relation_native_symbolic_inventory_20261215
target=/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2
mkdir "$study/native-qualification-v1"
mkdir "$target/native-results-v1"
sha256sum -c "$study/NATIVE_RUNTIME_SOURCE_V1.sha256" > "$study/native-qualification-v1/source-before.txt"
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for lane in tree heap lazy; do
  name="unit-$lane"
  taskset -c 0 "$target/native-monitor" "$target" "$study/native-qualification-v1/$name" "$study/runtime-commands-v1/$name.nul"
  test "$(cat "$study/native-qualification-v1/$name/build.exit")" -eq 0
done
for lane in original pairgraph heap lazy; do
  result="$target/native-results-v1/$lane"
  if test "$lane" = original; then export RELATION_ROOT_INTEGRATION_OUT="$result"
  elif test "$lane" = pairgraph; then export RELATION_PAIRGRAPH_OUT="$result"
  elif test "$lane" = heap; then export RELATION_HEAP_OUT="$result"
  else export RELATION_LAZY_OUT="$result"
  fi
  taskset -c 0 "$target/native-monitor" "$target" "$study/native-qualification-v1/native-$lane" "$study/runtime-commands-v1/native-$lane.nul"
  test "$(cat "$study/native-qualification-v1/native-$lane/build.exit")" -eq 0
  taskset -c 0 "$target/native-monitor" "$target" "$study/native-qualification-v1/audit-$lane" "$study/runtime-commands-v1/audit-$lane.nul"
  test "$(cat "$study/native-qualification-v1/audit-$lane/build.exit")" -eq 0
done
sha256sum -c "$study/NATIVE_RUNTIME_SOURCE_V1.sha256" > "$study/native-qualification-v1/source-after.txt"
python3 - <<'PY'
from pathlib import Path
import hashlib,json,stat
s=Path('research/relation_native_symbolic_inventory_20261215')
q=Path('/workspace/crypto-native-frontier/research/relation_native_frontier_20261209/qualification-20261215')
old=json.loads((q/'NATIVE_LITERAL_CUSTODY.json').read_text())
rows=[]
for lane in old['lanes']:
    baseline=Path(lane['qualified_control_path'])
    candidate=Path('/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2/native-results-v1')/lane['lane']
    expected={str(p.relative_to(baseline)):p for p in baseline.rglob('*')if p.is_file()}
    actual={str(p.relative_to(candidate)):p for p in candidate.rglob('*')if p.is_file()}
    assert set(expected)==set(actual)
    for name in expected:
        a,b=expected[name],actual[name]
        assert not a.is_symlink() and not b.is_symlink()
        assert stat.S_IMODE(a.stat().st_mode)==stat.S_IMODE(b.stat().st_mode)
        assert hashlib.sha256(a.read_bytes()).digest()==hashlib.sha256(b.read_bytes()).digest(),str(b)
    rows.append({'lane':lane['lane'],'strongest_control':str(baseline),'candidate':str(candidate),'literal_files':len(actual),'all_relative_paths_bytes_modes_equal':True})
assert sum(r['literal_files']for r in rows)==2344
(s/'NATIVE_LITERAL_CUSTODY_V1.json').open('x').write(json.dumps({'schema':'actual-symbolic-observer-native-literal-custody/v1','strongest_control':old['strongest_control'],'lanes':rows,'literal_files':2344,'all_bytes_modes_equal':True,'clock_observations':0},indent=2)+'\n')
PY
