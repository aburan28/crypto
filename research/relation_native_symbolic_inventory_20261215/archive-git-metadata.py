"""Reversibly archive only our obsolete temporary Git indexes, not build data."""
from pathlib import Path
import hashlib
import json
import lzma
import os
import stat

study = Path(__file__).resolve().parent
destination = Path('/workspace/git-metadata-index-archive-20261215-native-symbolic')
destination.mkdir(exist_ok=False)
names = [
    'frontier-followup-merge.index',
    'relation-fold-integration-v2.index',
    'relation-fold-integration.index',
    'relation-frontier-publication-integrated.index',
    'relation-p53-production-integration.index',
    'relation-runtime-integration.index',
]
assert not os.environ.get('GIT_INDEX_FILE')


def digest(stream):
    h = hashlib.sha256()
    size = 0
    for block in iter(lambda: stream.read(1048576), b''):
        h.update(block)
        size += len(block)
    return h.hexdigest(), size


before = os.statvfs('/workspace')
records = []
for name in names:
    source = Path('/tmp') / name
    original = source.lstat()
    assert stat.S_ISREG(original.st_mode) and not source.is_symlink()
    assert not Path(str(source) + '.lock').exists()
    with source.open('rb') as stream:
        assert stream.read(4) == b'DIRC'
    target = destination / (name + '.xz')
    with source.open('rb') as stream:
        expected, size = digest(stream)
    with source.open('rb') as stream, lzma.open(target, 'xb', preset=6) as out:
        for block in iter(lambda: stream.read(1048576), b''):
            out.write(block)
    with lzma.open(target, 'rb') as stream:
        actual, decoded = digest(stream)
    assert (actual, decoded) == (expected, size)
    with source.open('rb') as stream:
        assert digest(stream) == (expected, size)
    current = source.stat()
    assert current.st_mtime_ns == original.st_mtime_ns
    assert stat.S_IMODE(current.st_mode) == stat.S_IMODE(original.st_mode)
    record = {
        'source': str(source), 'archive': str(target),
        'original_bytes': size, 'original_sha256': expected,
        'original_mode': stat.S_IMODE(original.st_mode),
        'original_mtime_ns': original.st_mtime_ns,
        'archive_bytes': target.stat().st_size,
        'readback_hash_size_equal': True, 'loose_copy_reclaimed': False,
    }
    records.append(record)
    # The receipt precedes reclaim; an interrupted run retains the archive.
    (destination / 'MANIFEST.json').write_text(json.dumps(records, indent=2)+'\n')
    source.unlink()
    record['loose_copy_reclaimed'] = True
    (destination / 'MANIFEST.json').write_text(json.dumps(records, indent=2)+'\n')

after = os.statvfs('/workspace')
receipt = {
    'schema': 'reversible-own-temporary-git-index-archive/v1',
    'persistent_free_before': before.f_bavail * before.f_frsize,
    'persistent_free_after': after.f_bavail * after.f_frsize,
    'all_bytes_modes_preserved_with_readback': True,
    'no_active_worktree_index_changed': True,
    'no_source_evidence_build_target_or_image_changed': True,
    'restore_rule': 'Create absent original path from lzma stream; verify SHA/size, chmod original_mode, restore mtime_ns. Never overwrite an existing index.',
    'records': records,
}
(study / 'METADATA_ARCHIVE.json').open('x').write(json.dumps(receipt, indent=2)+'\n')
print('Archived and read back six obsolete temporary metadata indexes; free bytes', receipt['persistent_free_after'])
