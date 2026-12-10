"""Literal artifact custody comparisons only; all mathematics is checked by Rust."""
from pathlib import Path
import hashlib
import json
import tarfile

s = Path(__file__).resolve().parent
frozen = Path('research/relation_root_runtime_20261127/native-canonical.tar.gz')
prefixes = {'original': 'root-native-canonical-original-20261127/',
            'pairgraph': 'root-native-pairgraph-canonical-20261127/'}
expected = {k: {} for k in prefixes}
with tarfile.open(frozen, 'r:gz') as archive:
    for member in archive.getmembers():
        if not member.isfile():
            continue
        for lane, prefix in prefixes.items():
            if member.name.startswith(prefix):
                name = member.name[len(prefix):]
                assert not name.startswith('/') and '..' not in Path(name).parts
                assert name not in expected[lane]
                expected[lane][name] = archive.extractfile(member).read()
assert len(expected['original']) == 181 and len(expected['pairgraph']) == 433
records = []
for lane in ['original', 'pairgraph']:
    root = Path(f'/workspace/relation-heap-native-{lane}-20261209')
    actual = {str(p.relative_to(root)): p for p in root.rglob('*') if p.is_file()}
    assert set(actual) == set(expected[lane])
    for name, path in sorted(actual.items()):
        data = path.read_bytes()
        assert data == expected[lane][name], f'{lane}/{name}: literal bytes differ'
        records.append({'lane': lane, 'path': name, 'bytes': len(data),
                        'sha256': hashlib.sha256(data).hexdigest(), 'literal_frozen_bytes_equal': True})
heap_root = Path('/workspace/relation-heap-native-heap-20261209')
matrix = json.loads((heap_root / 'matrix.json').read_text())
assert matrix['paired_cases'] == 216
heap_records = []
for row in matrix['cases']:
    common = f'p{row["prime"]}-n{row["n"]}-{row["form"]}-{row["kernel"]}'
    case = common + '-' + row['native']
    for name in ['original.json', 'proof.json', 'basis.json']:
        data = (heap_root / case / name).read_bytes()
        assert data == expected['pairgraph'][common + '/' + name], f'{case}/{name}: bytes differ'
        heap_records.append({'path': case + '/' + name, 'bytes': len(data),
                             'sha256': hashlib.sha256(data).hexdigest(), 'literal_frozen_bytes_equal': True})
assert len(records) == 614 and len(heap_records) == 648
with (s / 'NATIVE_EQUIVALENCE.json').open('x') as f:
    json.dump({'schema': 'production-heap-literal-artifact-equivalence/v1',
               'canonical_archive': str(frozen), 'canonical_archive_sha256': hashlib.sha256(frozen.read_bytes()).hexdigest(),
               'legacy_complete_files': 614, 'new_heap_original_proof_basis_files': 648,
               'all_literal_bytes_equal': True, 'legacy_records': records, 'heap_records': heap_records,
               'arithmetic_replays': 'Separate Rust auditors; this program checks literal bytes only',
               'independent_instances': 6, 'timing_claim': False, 'original15x_achieved': False}, f, indent=2)
    f.write('\n')
print('614 complete legacy files and648new original/proof/basis files equal frozen bytes exactly.')
