"""Deterministic custody archives, with every archived member compared literally."""
from pathlib import Path
import hashlib
import io
import json
import tarfile

s = Path(__file__).resolve().parent

def package(name, entries):
    archive = s / name
    assert not archive.exists()
    expected = {}
    with tarfile.open(archive, 'w:xz', format=tarfile.PAX_FORMAT) as out:
        for relative, source in sorted(entries):
            assert source.is_file() and not source.is_symlink() and relative not in expected
            data = source.read_bytes()
            t = tarfile.TarInfo(relative)
            t.size = len(data)
            t.mode = source.stat().st_mode & 0o777
            t.uid = t.gid = t.mtime = 0
            t.uname = t.gname = ''
            out.addfile(t, io.BytesIO(data))
            expected[relative] = {'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest(), 'mode': t.mode}
    with tarfile.open(archive, 'r:xz') as check:
        assert len(check.getmembers()) == len(expected)
        assert {m.name for m in check.getmembers()} == set(expected)
        for m in check.getmembers():
            source = dict(entries)[m.name]
            data = check.extractfile(m).read()
            assert data == source.read_bytes() and m.mode == expected[m.name]['mode']
    return {'path': name, 'sha256': hashlib.sha256(archive.read_bytes()).hexdigest(),
            'bytes': archive.stat().st_size, 'members': expected, 'all_member_bytes_and_modes_checked': True}

native = []
for lane in ['original', 'pairgraph', 'heap']:
    root = Path(f'/workspace/relation-heap-native-{lane}-20261209')
    native += [(lane + '/' + str(p.relative_to(root)), p) for p in root.rglob('*') if p.is_file()]
assert len(native) == 1479
raw = [(str(p.relative_to(s / 'raw')), p) for p in (s / 'raw').rglob('*') if p.is_file()]
records = [package('native-current.tar.xz', native), package('run-records.tar.xz', raw)]
with (s / 'ARCHIVES.json').open('x') as f:
    json.dump({'schema': 'production-heap-custody-archives/v1', 'archives': records,
               'raw_local_files_preserved': True, 'native_complete_files': 1479}, f, indent=2)
    f.write('\n')
(s / 'RAW_RECORDS.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p}\n' for _,p in sorted(raw)))
(s / 'NATIVE_RECORDS.sha256').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p}\n' for _,p in sorted(native)))
print('1479complete native files and',len(raw),'raw records archived; every byte/mode checked.')
