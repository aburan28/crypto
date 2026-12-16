"""Metadata only: full-source snapshot, literal dependency guards and honest argv.

Does not invoke a compiler, worker, numerical experiment, or resource advice.
"""
from pathlib import Path
import hashlib
import json
import os
import shutil
import stat

here = Path.cwd().resolve()
study = here / 'research/relation_native_symbolic_inventory_20261215'
old = Path('/workspace/crypto-native-frontier')
q = old / 'research/relation_native_frontier_20261209/qualification-20261215/full-codegen'
target = Path('/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2')
target.mkdir(exist_ok=False)
source = target / 'source'
source.mkdir()
output = target / 'root-output'
output.mkdir()
durable = Path('/workspace/relation-native-symbolic-inventory-Root-20261215-v2')
durable.mkdir(exist_ok=False)


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


overlays = {'Cargo.toml', 'Cargo.lock', 'src/cryptanalysis/f4_fp/reuse.rs',
            'src/cryptanalysis/f4_fp/reuse/ordered_frontier.rs',
            'src/cryptanalysis/f4_fp/pair_certificate.rs'}
rows = []
for line in (q / 'BUILD_SOURCE.sha256').read_text().splitlines():
    digest, name = line.split('  ', 1)
    p = old / name
    assert p.is_file() and not p.is_symlink()
    assert sha(p) == digest, name
    chosen = here / name if name in overlays else p
    dest = source / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(chosen, dest)
    actual = sha(chosen)
    assert sha(dest) == actual
    rows.append({'relative': name, 'old_sha256': digest, 'sha256': actual,
                 'bytes': dest.stat().st_size,
                 'mode': stat.S_IMODE(dest.stat().st_mode),
                 'diagnostic_overlay': name in overlays})
assert overlays == {r['relative'] for r in rows if r['diagnostic_overlay']}
for p in sorted((here / 'crates/relation-native-symbolic-inventory').rglob('*')):
    if p.is_file():
        name = str(p.relative_to(here))
        assert name in {'crates/relation-native-symbolic-inventory/Cargo.toml',
                        'crates/relation-native-symbolic-inventory/src/lib.rs'}
        dest = source / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, dest)
        rows.append({'relative': name, 'sha256': sha(dest), 'bytes': dest.stat().st_size,
                     'mode': stat.S_IMODE(dest.stat().st_mode), 'new_helper': True})
assert len(rows) == 4665
(study / 'ROOT_SOURCE_SNAPSHOT_V2.json').open('x').write(json.dumps(rows, indent=2)+'\n')
with (study / 'ROOT_SOURCE_SNAPSHOT_V2.sha256').open('x') as f:
    for row in rows:
        f.write(row['sha256']+'  '+str(source/row['relative'])+'\n')

cache = json.loads((q / 'STAGED_CACHE_REVERIFIED.json').read_text())
deps = []
for row in cache['files']:
    p = Path(row['path'])
    if p.name == '.rustc_info.json':
        continue  # Mutable Cargo tool cache, never a compiler input.
    assert p.is_file() and not p.is_symlink()
    assert (p.stat().st_size, stat.S_IMODE(p.stat().st_mode), sha(p)) == (
        row['bytes'], row['mode'], row['sha256']), str(p)
    deps.append({'path': str(p), 'sha256': row['sha256'], 'bytes': row['bytes'],
                 'mode': row['mode'], 'origin': 'qualified staged dependencies'})
old_command = json.loads((q / 'COMPILER-root.json').read_text())
assert old_command['declared_profile_matches']
argv = old_command['argv'][:]
extra = set()
for i, arg in enumerate(argv[:-1]):
    if arg == '--extern':
        p = Path(argv[i+1].split('=', 1)[1])
        extra.add(p)
        if p.suffix == '.rmeta' and p.with_suffix('.rlib').is_file():
            extra.add(p.with_suffix('.rlib'))
known = {r['path'] for r in deps}
for p in sorted(extra):
    if str(p) not in known:
        assert p.is_file() and not p.is_symlink()
        deps.append({'path': str(p), 'sha256': sha(p), 'bytes': p.stat().st_size,
                     'mode': stat.S_IMODE(p.stat().st_mode),
                     'origin': 'actual qualified Root direct dependency; literal read-only reuse, not fresh producer/checker compilation'})
assert not any(Path(r['path']).name.startswith(('libcrypto_lib-', 'crypto_lib-')) for r in deps)
(study / 'ROOT_DEPENDENCY_GUARDS_V2.json').open('x').write(json.dumps(deps, indent=2)+'\n')
with (study / 'ROOT_DEPENDENCY_GUARDS_V2.sha256').open('x') as f:
    for row in deps:
        f.write(row['sha256']+'  '+row['path']+'\n')

for i, arg in enumerate(argv):
    if arg == str(old/'src/lib.rs'):
        argv[i] = str(source/'src/lib.rs')
    elif arg == 'metadata=b4baaf6de61ab392':
        argv[i] = 'metadata=native_symbolic_inventory_20261215_v2'
    elif arg == 'extra-filename=-c4ed04db1c80076a':
        argv[i] = 'extra-filename=-native-symbolic-inventory-20261215-v2'
    elif arg == old_command['output_dir']:
        argv[i] = str(output)
    elif arg.startswith('cfg(feature, values('):
        assert arg.endswith('))')
        argv[i] = arg[:-2]+', "relation-native-symbolic-inventory"))'
helper = target/'helper-output'
helper.mkdir()
argv += ['--cfg', 'feature="relation-native-symbolic-inventory"',
         '--extern', 'relation_native_symbolic_inventory='+str(helper/'librelation_native_symbolic_inventory.rlib'),
         '-L', 'dependency='+str(helper)]
assert not any(a.startswith('metadata=b4baaf6') or a == old_command['output_dir'] for a in argv)
wrapped = ['taskset','-c','0','timeout','--signal=TERM','--kill-after=10','900',
           'prlimit','--as=12884901888','--fsize=1073741824','--',*argv]
(study/'ROOT_COMMAND_V2.json').open('x').write(json.dumps({
    'schema':'honest-new-manual-full-Root-context/v1','argv':wrapped,
    'not_Cargo':True,'Root_nonlibtest':True,'opt_level':0,'CGU':256,'LTO':'off',
    'dependency_CGU':16,'default_features':False,
    'features':['relation-native-ordered-frontier','relation-p53-fold','relation-native-symbolic-inventory'],
    'env_whitelist':{'CARGO_MANIFEST_DIR':str(source),'CARGO_PKG_VERSION':'0.1.0',
                     'CRYPTO_BUILD_GIT_COMMIT':'abde73acb606dab2fc27e70a1c0bc50a6e2e6381',
                     'CRYPTO_BUILD_GIT_DIRTY':'true'},
    'new_complete_sources':len(rows),'old_Root_artifacts_are_inputs':False},indent=2)+'\n')
(study/'ROOT_COMMAND_V2.nul').open('xb').write(b'\0'.join(os.fsencode(a)for a in wrapped)+b'\0')
print('Complete source snapshot',len(rows),'files;',len(deps),'literal dependency files verified; compiler not launched')
