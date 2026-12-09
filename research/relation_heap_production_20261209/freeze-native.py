"""Freeze actual workers and source/input custody before any native call."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

s = Path(__file__).resolve().parent
old = Path('research/relation_native_filebacked_20261209')
assert (s / 'raw/audit-build-v2.exit').read_text().strip() == '0'
for lane in ['original', 'pairgraph', 'heap']:
    assert (s / f'raw/compile-{lane}.exit').read_text().strip() == '0'

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        while b := f.read(1048576):
            h.update(b)
    return h.hexdigest()

original_hashes = {line.split('  ', 1)[1]: line.split('  ', 1)[0]
                   for line in (old / 'PRECALL_WORKERS.sha256').read_text().splitlines()}
workers = Path('/workspace/relation-heap-workers-20261209')
workers.mkdir(exist_ok=False)
sources = {lane: Path('/workspace/relation-heap-gnu-build-20261209') / lane
           for lane in ['original', 'pairgraph', 'heap']}
sources['heap-audit'] = Path('/workspace/relation-heap-checker-build-20261209/release/heap-independent-audit')
for name in ['baseline-audit', 'pairgraph-audit']:
    p = Path('/workspace/relation-workers-20261209') / name
    assert sha(p) == original_hashes[str(p)]
    sources[name] = p
entries = {}
for name, source in sources.items():
    target = workers / name
    shutil.copy2(source, target)
    target.chmod(0o555)
    assert sha(source) == sha(target)
    entries[str(target)] = {'sha256': sha(target), 'bytes': target.stat().st_size,
                            'source': str(source), 'frozen': True}
(s / 'PRECALL_WORKERS.sha256').write_text(''.join(f'{v["sha256"]}  {k}\n' for k, v in entries.items()))
inputs = (old / 'PRECALL_INPUTS.sha256').read_text()
p = Path('research/relation_root_runtime_20261127/native-canonical.tar.gz')
inputs += f'{sha(p)}  {p}\n'
(s / 'PRECALL_INPUTS.sha256').write_text(inputs)
files = {Path(line.split('  ', 1)[1]) for line in (s / 'BUILD_SOURCE.sha256').read_text().splitlines()}
files |= {p for p in s.rglob('*') if p.is_file() and 'raw' not in p.relative_to(s).parts
          and '__pycache__' not in p.parts and p.name not in ['PRECALL_SOURCE.sha256', 'PRECALL.json']}
(s / 'PRECALL_SOURCE.sha256').write_text(''.join(f'{sha(p)}  {p}\n' for p in sorted(files)))
with (s / 'PRECALL.json').open('x') as f:
    json.dump({'schema': 'production-heap-native-precall/v1', 'workers': entries,
               'source_files': len(files), 'cpu': 0, 'numerical_threads': 1,
               'address_bytes': 2147483648, 'file_bytes': 134217728, 'per_call_seconds': 1200,
               'legacy_auditors': 'Unchanged previously pinned source9a Tree workers; exact frozen control/source and old publication retained',
               'heap_auditor': 'New roster/binding adapter with frozen Tree arithmetic; independent of production Heap',
               'original_native_cases': 36, 'legacy_native_pairs': 108,
               'new_tree_heap_native_pairs': 216, 'new_public_mutation_assertions': 1836,
               'new_unsupported_checks': 8,
               'fresh_source_codegen256': True, 'normal_cargo_archive_exit': 101,
               'runtime_result': 'uncomputed before calls', 'comparative_timings': False,
               'original15x_achieved': False}, f, indent=2)
    f.write('\n')
print('Six immutable workers and complete source/input rosters frozen before native execution.')
