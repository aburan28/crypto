"""Prepare standard native thin-archive inputs; no mathematical calls."""
from pathlib import Path
import hashlib
import json
import shlex
import shutil
import subprocess
import sys

s = Path(__file__).resolve().parent
mode = sys.argv[1]
if mode == 'fixture':
    objects = sorted((s / 'partial-link-fixture/reference').glob('archive_fixture.*.rcgu.o'))
    old = Path('/workspace/relation-split-fixture-20261209')
    out = Path('/workspace/relation-thin-fixture-20261209')
else:
    assert mode == 'production'
    assert (s / 'THIN_FIXTURE_PASS').read_text().strip() == 'passed'
    pin = json.loads((s / 'ARCHIVE_INPUTS.json').read_text())
    objects = [Path(n) for n in pin['objects']]
    assert len(objects) == 256
    for p in objects:
        assert hashlib.sha256(p.read_bytes()).hexdigest() == pin['files'][str(p)]['sha256']
    old = Path('/workspace/relation-split-production-20261209')
    out = Path('/workspace/relation-thin-production-20261209')
    out.mkdir(exist_ok=False)
archive = out / 'libcrypto-sidecars.a'
command = ['timeout', '--signal=TERM', '--kill-after=10', '120',
           'ar', 'crsDT', str(archive), *[str(p.resolve()) for p in objects]]
subprocess.run(command, check=True)
names = subprocess.check_output(['ar', 't', str(archive)], text=True).splitlines()
assert {str(Path(n).resolve()) for n in names} == {str(p.resolve()) for p in objects}
assert len(names) == len(objects)
shutil.copytree(old / 'bin', out / 'bin')
p = out / 'link.sh'
p.write_text('#!/bin/sh\nset -eu\nexec /usr/bin/cc -B ' + shlex.quote(str(out / 'bin') + '/') +
             ' ' + shlex.quote(str(archive)) + ' "$@"\n')
p.chmod(0o555)
with (s / f'THIN_{mode.upper()}_INPUTS.json').open('x') as f:
    files = [archive, p, *objects, out / 'bin/ld', out / 'bin/ld.lld']
    json.dump({'schema': 'thin-native-archive-build-inputs/v1', 'mode': mode,
               'command': command, 'members': names,
               'files': {str(p): {'sha256': hashlib.sha256(p.read_bytes()).hexdigest(),
                                  'bytes': p.stat().st_size} for p in files},
               'all_original_objects_retained': True, 'no_cap_increase': True}, f, indent=2)
    f.write('\n')
print('Standard thin archive prepared:', mode, len(objects), 'members')
