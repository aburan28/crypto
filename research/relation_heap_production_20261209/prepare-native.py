"""Pin fresh production codegen and prepare the already qualified native link route."""
from pathlib import Path
import hashlib
import json
import shlex
import shutil
import subprocess

s = Path(__file__).resolve().parent
old = Path('research/relation_native_filebacked_20261209')
assert (s / 'raw/build.exit').read_text().strip() == '101'
assert json.loads((s / 'COMPILER.json').read_text())['declared_profile_matches']
subprocess.run(['sha256sum', '-c', str(s / 'BUILD_SOURCE.sha256')], check=True,
               stdout=(s / 'raw/native-prepare-source.stdout').open('x'))
root = Path(json.loads((s / 'COMPILER_ARGV.json').read_text())['root_out_dir'])
objects = sorted(root.glob('crypto_lib-*.rcgu.o'))
metadata, = list(root.glob('libcrypto_lib-*.rmeta'))
assert len(objects) == 256
launched = (s / 'raw/build.pid').stat().st_mtime_ns
assert all(p.stat().st_mtime_ns > launched for p in [metadata, *objects])

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        while b := f.read(1048576):
            h.update(b)
    return h.hexdigest()

files = {str(p): {'bytes': p.stat().st_size, 'sha256': sha(p)} for p in [metadata, *objects]}
previous = json.loads((old / 'ARCHIVE_INPUTS.json').read_text())
assert files[str(metadata)]['sha256'] != previous['files'][previous['root_metadata']]['sha256']
with (s / 'ARCHIVE_INPUTS.json').open('x') as f:
    json.dump({'schema': 'fresh-full-production-codegen/v1', 'root_metadata': str(metadata),
               'objects': list(map(str, objects)), 'files': files,
               'all256objects_and_metadata_new_since_compiler_launch': True,
               'normal_cargo_exit': 101, 'normal_cargo_failure_retained': True,
               'profile': 'opt0, LTOoff, rootCG256, dependencyCG16, non-libtest',
               'source_manifest': 'BUILD_SOURCE.sha256'}, f, indent=2)
    f.write('\n')
base = Path('/workspace/relation-heap-gnu-production-20261209')
base.mkdir(exist_ok=False)
shutil.copy2(metadata, base / 'lib.rmeta')
interface = base / metadata.name.replace('.rmeta', '.rlib')
archive = base / 'libcrypto-sidecars.a'
limits = ['taskset', '-c', '0', 'timeout', '--signal=TERM', '--kill-after=10', '120',
          'prlimit', '--as=2147483648', '--fsize=268435456', '--']
for name, command in [('interface', ['ar', 'crsD', str(interface), str(base / 'lib.rmeta')]),
                      ('thin', ['ar', 'crsDT', str(archive), *map(str, objects)])]:
    with (s / f'raw/native-{name}-ar.stdout').open('x') as out, (s / f'raw/native-{name}-ar.stderr').open('x') as err:
        r = subprocess.run(limits + command, stdout=out, stderr=err)
    (s / f'raw/native-{name}-ar.exit').write_text(str(r.returncode) + '\n')
    assert r.returncode == 0
assert subprocess.check_output(['ar', 't', str(interface)], text=True).splitlines() == ['lib.rmeta']
assert subprocess.check_output(['ar', 'p', str(interface), 'lib.rmeta']) == metadata.read_bytes()
members = subprocess.check_output(['ar', 't', str(archive)], text=True).splitlines()
assert len(members) == 256 and set(members) == set(map(str, objects))
bin_dir = base / 'bin'
bin_dir.mkdir()
for name in ['ld', 'ld.lld']:
    p = bin_dir / name
    p.write_text('#!/bin/sh\nset -eu\nexec /usr/bin/ld.bfd --no-keep-memory --reduce-memory-overheads "$@"\n')
    p.chmod(0o555)
linker = base / 'link.sh'
linker.write_text('#!/bin/bash\nset -eu\nrelation_link_args=()\nfor relation_link_arg in "$@"; do\n'
                  '  if test "$relation_link_arg" != ' + shlex.quote(str(interface)) + '; then\n'
                  '    relation_link_args+=("$relation_link_arg")\n  fi\ndone\n'
                  'exec /usr/bin/cc -B ' + shlex.quote(str(bin_dir) + '/') +
                  ' -Wl,--start-group ' + shlex.quote(str(archive)) +
                  ' "${relation_link_args[@]}" -Wl,--end-group\n')
linker.chmod(0o555)
previous = json.loads((old / 'GNU_COMMANDS.json').read_text())
replacements = {
    '/workspace/relation-build-20261209': '/workspace/relation-heap-root-build-20261209',
    str((old / 'harness').resolve()): str((s / 'harness').resolve()),
    previous['root_interface_archive']['path']: str(interface),
    '/workspace/relation-gnu-production-20261209/link.sh': str(linker),
    '/workspace/relation-gnu-build-20261209': '/workspace/relation-heap-gnu-build-20261209',
}
def replace(value):
    for a, b in replacements.items():
        value = value.replace(a, b)
    return value

out = Path('/workspace/relation-heap-gnu-build-20261209')
out.mkdir(exist_ok=False)
commands = {}
for lane in ['original', 'pairgraph', 'heap']:
    previous_lane = 'pairgraph' if lane == 'heap' else lane
    argv = [replace(v) for v in previous['commands'][previous_lane]['argv']]
    if lane == 'heap':
        argv[argv.index('--crate-name') + 1] = 'heap_replay'
        argv[argv.index('--test') + 1] = str(s / 'harness/tests/heap_replay.rs')
        argv[argv.index('-o') + 1] = str(out / 'heap')
    source = Path(argv[argv.index('--test') + 1])
    if lane != 'heap':
        assert source.read_bytes() == Path(previous['commands'][lane]['source']).read_bytes()
    commands[lane] = {'argv': argv, 'source': str(source), 'source_sha256': sha(source),
                      'output': argv[argv.index('-o') + 1]}
with (s / 'GNU_COMMANDS.json').open('x') as f:
    json.dump({'schema': 'fresh-production-heap-native-commands/v1', 'commands': commands,
               'linker': str(linker), 'interface': str(interface), 'thin_archive': str(archive),
               'all256production_objects_available': True,
               'metadata_interface_omitted_only_from_native_final_link': True,
               'no_archive_fingerprint_or_cargo_success_spoofing': True,
               'normal_cargo_failure_retained': True,
               'files': {str(p): {'bytes': p.stat().st_size, 'sha256': sha(p)}
                         for p in [interface, archive, linker, bin_dir / 'ld', bin_dir / 'ld.lld']}}, f, indent=2)
    f.write('\n')
print('All256fresh production objects/metadata pinned; exact complete thin GNU route prepared.')
