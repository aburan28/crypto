"""Freeze byte-exact executables and custody metadata before mathematical calls."""
from pathlib import Path
import hashlib
import json
import shutil

s = Path(__file__).resolve().parent
assert (s / 'raw/gnu-audit-build.exit').read_text().strip() == '0'
workers = Path('/workspace/relation-workers-20261209')
workers.mkdir(exist_ok=True)
records = {}
for name in ['baseline-audit', 'pairgraph-audit']:
    source = Path('/workspace/relation-build-20261209/release') / name
    target = workers / name
    assert source.is_file() and not target.exists()
    shutil.copy2(source, target)
    target.chmod(0o555)
    h = hashlib.sha256(target.read_bytes()).hexdigest()
    assert h == hashlib.sha256(source.read_bytes()).hexdigest()
    records[name] = {'path': str(target), 'sha256': h, 'bytes': target.stat().st_size}
with (s / 'AUDITORS_PRECALL.json').open('x') as f:
    json.dump({'schema': 'restored-auditor-custody/v1', 'workers': records,
               'source': 'BUILD_SOURCE.sha256', 'dependency_lock': 'audit/Cargo.lock',
               'frozen_before_calls': True, 'signed_execution': False,
               'build_caps': {'seconds': 120, 'address_bytes': 2147483648,
                              'file_bytes': 134217728, 'cpu': 0, 'threads': 1}}, f, indent=2)
    f.write('\n')
print('Both separately built auditor executables frozen before calls.')
