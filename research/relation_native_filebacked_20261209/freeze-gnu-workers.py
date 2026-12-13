"""Freeze genuine executables and their exact source/input custody before calls."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import shutil

s = Path(__file__).resolve().parent
assert not (s / 'PRECALL.json').exists()
assert (s / 'raw/gnu-audit-build.exit').read_text().strip() == '0'
assert all((s / f'raw/gnu-{lane}.exit').read_text().strip() == '0'
           for lane in ['original', 'pairgraph'])
workers = Path('/workspace/relation-workers-20261209')
workers.mkdir(exist_ok=True)
records = {}
for lane in ['original', 'pairgraph']:
    source = Path('/workspace/relation-gnu-build-20261209') / lane
    target = workers / f'gnu-{lane}'
    assert source.is_file() and not target.exists()
    shutil.copy2(source, target)
    target.chmod(0o555)
    h = hashlib.sha256(target.read_bytes()).hexdigest()
    assert h == hashlib.sha256(source.read_bytes()).hexdigest()
    records[lane] = {'path': str(target), 'sha256': h, 'bytes': target.stat().st_size}
for name in ['baseline-audit', 'pairgraph-audit']:
    p = workers / name
    assert p.is_file() and not p.stat().st_mode & 0o222
    records[name] = {'path': str(p), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest(),
                     'bytes': p.stat().st_size}
lines = (s / 'BUILD_SOURCE.sha256').read_text().splitlines()
for name in ['run-gnu.sh', 'freeze-gnu-workers.py', 'freeze-gnu-auditors.py',
             'build-auditors-gnu.sh', 'GNU_COMMANDS.json', 'GNU_PRODUCTION_INPUTS.json',
             'THIN_PRODUCTION_INPUTS.json', 'SPLIT_PRODUCTION_INPUTS.json',
             'ARCHIVE_INPUTS.json', 'NATIVE_BUILD_OUTCOME.json']:
    p = s / name
    lines.append(hashlib.sha256(p.read_bytes()).hexdigest() + '  ' +
                 str(p.relative_to(Path.cwd())))
with (s / 'PRECALL_SOURCE.sha256').open('x') as f:
    f.write('\n'.join(lines) + '\n')
with (s / 'PRECALL_WORKERS.sha256').open('x') as f:
    f.write(''.join(v['sha256'] + '  ' + v['path'] + '\n' for v in records.values()))
outputs = ['/workspace/relation-gnu-native-original-20261209',
           '/workspace/relation-gnu-native-pairgraph-20261209']
assert all(not Path(p).exists() for p in outputs)
with (s / 'PRECALL.json').open('x') as f:
    json.dump({'schema': 'restored-full-source-native-precall/v1',
               'UTC': datetime.now(timezone.utc).isoformat(), 'workers': records,
               'source_manifest': 'PRECALL_SOURCE.sha256',
               'source_manifest_sha256': hashlib.sha256((s / 'PRECALL_SOURCE.sha256').read_bytes()).hexdigest(),
               'input_manifest': 'PRECALL_INPUTS.sha256', 'outputs': outputs,
               'source_main': '9a94938e1eb34593477c3ec1e8bf606a6c164299',
               'library_build_route': 'full production codegen, metadata/native thin split, GNU final link',
               'normal_cargo_exit_retained': 101, 'cpu': 0, 'threads': 1,
               'native_cases': 36, 'matched_pairs': 108, 'proof_audits': 144,
               'signed_execution': False, 'timing': False}, f, indent=2)
    f.write('\n')
print('Fresh full-source native/auditor worker bytes frozen before all calls.')
