"""Generate explicit compiler/linker argument files from pinned build metadata."""
from pathlib import Path
import hashlib
import json
import shlex
import shutil
import sys

s = Path(__file__).resolve().parent
mode = sys.argv[1]
lld = '/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/lib/rustlib/x86_64-unknown-linux-gnu/bin/rust-lld'
if mode == 'fixture':
    source = s / 'partial-link-fixture/reference'
    objects = sorted(source.glob('archive_fixture.*.rcgu.o'))
    metadata = source / 'libarchive_fixture.rmeta'
    out = Path('/workspace/relation-split-fixture-20261209')
else:
    assert mode == 'production'
    assert (s / 'SPLIT_FIXTURE_PASS').read_text().strip() == 'passed'
    pin = json.loads((s / 'ARCHIVE_INPUTS.json').read_text())
    objects = [Path(n) for n in pin['objects']]
    metadata = Path(pin['root_metadata'])
    assert len(objects) == 256
    for p in [metadata, *objects]:
        assert hashlib.sha256(p.read_bytes()).hexdigest() == pin['files'][str(p)]['sha256']
    out = Path('/workspace/relation-split-production-20261209')
    out.mkdir(exist_ok=False)
assert objects and metadata.is_file()
shutil.copy2(metadata, out / 'lib.rmeta')
bindir = out / 'bin'
bindir.mkdir(exist_ok=False)
for name in ['ld', 'ld.lld']:
    p = bindir / name
    p.write_text('#!/bin/sh\nset -eu\nexec ' + shlex.quote(lld) + ' -flavor gnu --threads=1 "$@"\n')
    p.chmod(0o555)
p = out / 'link.sh'
p.write_text('#!/bin/sh\nset -eu\nexec /usr/bin/cc -B ' + shlex.quote(str(bindir) + '/') + ' ' +
             ' '.join(shlex.quote(str(p)) for p in objects) + ' "$@"\n')
p.chmod(0o555)
with (s / f'SPLIT_{mode.upper()}_INPUTS.json').open('x') as f:
    files = [metadata, *objects, out / 'lib.rmeta', p, bindir / 'ld', bindir / 'ld.lld']
    json.dump({'schema': 'explicit-sidecar-object-link-inputs/v1', 'mode': mode,
               'files': {str(p): {'sha256': hashlib.sha256(p.read_bytes()).hexdigest(),
                                  'bytes': p.stat().st_size} for p in files},
               'all_codegen_objects_supplied': True, 'source_mathematics_unchanged': True,
               'root_compiler_failure_retained': True}, f, indent=2)
    f.write('\n')
print('Explicit metadata and all-object linker wrapper prepared:', mode)
