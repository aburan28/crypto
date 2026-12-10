"""Complete and verify a compiler archive from pinned compiler-output bytes only."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

s = Path(__file__).resolve().parent
pin = json.loads((s / 'ARCHIVE_INPUTS.json').read_text())
assert (s / 'archive-fixture/fixture-complete').read_text().strip() == 'passed'
assert (s / 'raw/build.exit').read_text().strip() == '101'
assert not (s / 'ARCHIVE_COMPLETE.json').exists()


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        while b := f.read(1048576):
            h.update(b)
    return h.hexdigest()


for name, info in pin['files'].items():
    p = Path(name)
    assert p.is_file() and p.stat().st_size == info['bytes'] and digest(p) == info['sha256']
with (s / 'raw/assembly-pre-source.stdout').open('x') as log:
    subprocess.run(['sha256sum', '-c', str(s / 'BUILD_SOURCE.sha256')], check=True, stdout=log)
archive = Path(pin['archive_output'])
archive.parent.mkdir(exist_ok=False)
meta = archive.parent / 'lib.rmeta'
shutil.copy2(pin['root_metadata'], meta)
assert digest(meta) == pin['files'][pin['root_metadata']]['sha256']
command = ['ar', 'crsD', str(archive), str(meta), *pin['objects']]
with (s / 'raw/assembly-command.json').open('x') as f:
    json.dump({'argv': command, 'cpu': 0, 'address_bytes': 2147483648,
               'file_bytes': 1073741824, 'seconds': 120}, f, indent=2)
    f.write('\n')
with (s / 'raw/assembly-ar.stdout').open('x') as out, (s / 'raw/assembly-ar.stderr').open('x') as err:
    subprocess.run(['timeout', '--signal=TERM', '--kill-after=10', '120', *command],
                   check=True, stdout=out, stderr=err)
expected = {'lib.rmeta': pin['files'][pin['root_metadata']]}
expected.update({Path(n).name: pin['files'][n] for n in pin['objects']})
names = subprocess.check_output(['ar', 't', str(archive)], text=True).splitlines()
assert len(names) == len(expected) and set(names) == set(expected)
for name in names:
    child = subprocess.Popen(['ar', 'p', str(archive), name], stdout=subprocess.PIPE)
    h = hashlib.sha256()
    count = 0
    while b := child.stdout.read(1048576):
        h.update(b)
        count += len(b)
    assert child.wait() == 0
    assert count == expected[name]['bytes'] and h.hexdigest() == expected[name]['sha256']
for name, info in pin['files'].items():
    assert digest(Path(name)) == info['sha256']
with (s / 'raw/assembly-post-source.stdout').open('x') as log:
    subprocess.run(['sha256sum', '-c', str(s / 'BUILD_SOURCE.sha256')], check=True, stdout=log)
with (s / 'ARCHIVE_COMPLETE.json').open('x') as f:
    json.dump({'schema': 'separate-process-production-archive/v1', 'path': str(archive),
               'sha256': digest(archive), 'bytes': archive.stat().st_size,
               'members': names, 'every_member_byte_verified': True,
               'original_inputs_and_source_unchanged': True, 'original_cargo_exit': 101,
               'native_qualification': 'uncomputed until all fresh linked tests/audits pass',
               'performance_qualification': False}, f, indent=2)
    f.write('\n')
print('Full production archive assembled separately; every member byte verified.')
