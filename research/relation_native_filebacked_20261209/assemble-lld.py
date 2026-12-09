"""Bounded standard partial-link/archive build utility; no mathematical execution."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

s = Path(__file__).resolve().parent
pin = json.loads((s / 'ARCHIVE_INPUTS.json').read_text())
assert (s / 'LLD_FIXTURE_PASS').read_text().strip() == 'passed'
assert not (s / 'LLD_ARCHIVE_COMPLETE.json').exists()


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        while b := f.read(1048576):
            h.update(b)
    return h.hexdigest()


for name, info in pin['files'].items():
    assert digest(Path(name)) == info['sha256']
out = Path('/workspace/relation-lld-link-20261209')
out.mkdir(exist_ok=False)
meta = out / 'lib.rmeta'
shutil.copy2(pin['root_metadata'], meta)
combined = out / 'crypto_lib-combined.rcgu.o'
archive = out / 'libcrypto_lib-8642d2adc703405f.rlib'
commands = [
    ['/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/lib/rustlib/x86_64-unknown-linux-gnu/bin/rust-lld', '-flavor', 'gnu', '-r', '--threads=1', '-o', str(combined), *pin['objects']],
    ['ar', 'crsD', str(archive), str(meta), str(combined)],
]
with (s / 'raw/lld-archive-commands.json').open('x') as f:
    json.dump({'argv': commands, 'cpu': 0, 'address_bytes': 2147483648,
               'file_bytes': 1073741824, 'seconds_each': 120}, f, indent=2)
    f.write('\n')
for label, command in zip(['link', 'ar'], commands):
    with (s / 'raw' / f'lld-archive-{label}.stdout').open('x') as stdout, \
            (s / 'raw' / f'lld-archive-{label}.stderr').open('x') as stderr:
        subprocess.run(['timeout', '--signal=TERM', '--kill-after=10', '120', *command],
                       check=True, stdout=stdout, stderr=stderr)
subprocess.run(['readelf', '--wide', '--headers', '--sections', str(combined)],
               check=True, stdout=subprocess.DEVNULL)
names = subprocess.check_output(['ar', 't', str(archive)], text=True).splitlines()
assert names == ['lib.rmeta', combined.name]
for path in [meta, combined]:
    child = subprocess.Popen(['ar', 'p', str(archive), path.name], stdout=subprocess.PIPE)
    h = hashlib.sha256()
    count = 0
    while b := child.stdout.read(1048576):
        h.update(b)
        count += len(b)
    assert child.wait() == 0 and count == path.stat().st_size and h.hexdigest() == digest(path)
assert digest(meta) == pin['files'][pin['root_metadata']]['sha256']
for name, info in pin['files'].items():
    assert digest(Path(name)) == info['sha256']
with (s / 'raw/lld-archive-post-source.stdout').open('x') as log:
    subprocess.run(['sha256sum', '-c', str(s / 'BUILD_SOURCE.sha256')], check=True, stdout=log)
with (s / 'LLD_ARCHIVE_COMPLETE.json').open('x') as f:
    json.dump({'schema': 'partially-linked-full-production-archive/v1',
               'path': str(archive), 'sha256': digest(archive), 'bytes': archive.stat().st_size,
               'combined_object': {'path': str(combined), 'sha256': digest(combined),
                                   'bytes': combined.stat().st_size},
               'metadata_bytes_unchanged': True, 'all_original_codegen_artifacts_unchanged': True,
               'members': names, 'every_new_archive_member_byte_verified': True,
               'original_cargo_exit': 101, 'regular_archive_size_refusal_retained': True,
               'native_qualification': 'uncomputed until fresh native/proof/failure checks',
               'performance_qualification': False}, f, indent=2)
    f.write('\n')
print('Separate partial-link production archive complete; all original bytes retained.')
