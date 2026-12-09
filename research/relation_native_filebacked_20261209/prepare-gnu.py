"""Generate a GNU low-memory final-link command from already pinned build inputs."""
from pathlib import Path
import hashlib
import json
import shlex
import sys

s = Path(__file__).resolve().parent
mode = sys.argv[1]
if mode == 'fixture':
    base = Path('/workspace/relation-thin-fixture-20261209')
    out = Path('/workspace/relation-gnu-fixture-20261209')
    metadata = '/workspace/relation-split-fixture-20261209/libarchive_fixture.rlib'
else:
    assert mode == 'production'
    assert (s / 'GNU_FIXTURE_PASS').read_text().strip() == 'passed'
    base = Path('/workspace/relation-thin-production-20261209')
    out = Path('/workspace/relation-gnu-production-20261209')
    metadata = '/workspace/relation-split-production-20261209/libcrypto_lib-8642d2adc703405f.rlib'
out.mkdir(exist_ok=False)
bindir = out / 'bin'
bindir.mkdir()
for name in ['ld', 'ld.lld']:
    p = bindir / name
    p.write_text('#!/bin/sh\nset -eu\nexec /usr/bin/ld.bfd --no-keep-memory --reduce-memory-overheads "$@"\n')
    p.chmod(0o555)
p = out / 'link.sh'
p.write_text('#!/bin/bash\nset -eu\nrelation_link_args=()\nfor relation_link_arg in "$@"; do\n' +
             '  if test "$relation_link_arg" != ' + shlex.quote(metadata) + '; then\n' +
             '    relation_link_args+=("$relation_link_arg")\n  fi\ndone\n' +
             'exec /usr/bin/cc -B ' + shlex.quote(str(bindir) + '/') +
             ' -Wl,--start-group ' + shlex.quote(str(base / 'libcrypto-sidecars.a')) +
             ' "${relation_link_args[@]}" -Wl,--end-group\n')
p.chmod(0o555)
with (s / f'GNU_{mode.upper()}_INPUTS.json').open('x') as f:
    files = [p, bindir / 'ld', bindir / 'ld.lld', base / 'libcrypto-sidecars.a', Path(metadata)]
    json.dump({'schema': 'gnu-final-link-resource-inputs/v1', 'mode': mode,
               'files': {str(p): {'sha256': hashlib.sha256(p.read_bytes()).hexdigest(),
                                  'bytes': p.stat().st_size} for p in files},
               'all_object_source': 'THIN_PRODUCTION_INPUTS.json' if mode == 'production' else 'THIN_FIXTURE_INPUTS.json',
               'metadata_only_archive_removed_from_native_link_not_rustc': metadata,
               'compiler_and_runtime_caps_unchanged': True}, f, indent=2)
    f.write('\n')
