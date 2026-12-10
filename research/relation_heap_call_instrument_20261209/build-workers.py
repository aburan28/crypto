"""Compile source-matched callers against the immutable full-production codegen."""
from pathlib import Path
import hashlib
import json
import subprocess

s = Path(__file__).resolve().parent
old = Path('research/relation_heap_production_20261209')


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        while b := f.read(1048576):
            h.update(b)
    return h.hexdigest()


# Reuse only the already qualified complete production objects and metadata.
root = json.loads((old / 'ARCHIVE_INPUTS.json').read_text())
for name, item in root['files'].items():
    assert Path(name).stat().st_size == item['bytes'] and sha(Path(name)) == item['sha256']
link = json.loads((old / 'GNU_COMMANDS.json').read_text())
for name, item in link['files'].items():
    assert Path(name).stat().st_size == item['bytes'] and sha(Path(name)) == item['sha256']
compiler = json.loads((old / 'COMPILER_ARGV.json').read_text())['argv']
checker = [compiler[i+1] for i, a in enumerate(compiler[:-1]) if a == '--extern'
           and compiler[i+1].startswith('relation_replay_checker=')]
assert len(checker) == 1
base = link['commands']['original']['argv']
outputs = Path('/workspace/relation-heap-call-native-build-20261209')
outputs.mkdir(exist_ok=False)
commands = {}
for name in ['qualified-tree-worker', 'heap-worker']:
    source = s / 'workers' / (name + '.rs')
    argv = list(base)
    argv[argv.index('--crate-name')+1] = name.replace('-', '_')
    index = argv.index('--test')
    argv[index:index+2] = [str(source)]
    argv[argv.index('-o')+1] = str(outputs / name)
    argv += ['--extern', checker[0]]
    commands[name] = {'argv': argv, 'source_sha256': sha(source),
                      'shared_source_sha256': sha(s / 'src/matched_root_worker.rs'),
                      'output': str(outputs / name)}
    unit = list(argv)
    unit += ['--test']
    unit[unit.index('-o')+1] = str(outputs / (name + '-unit'))
    commands[name+'-unit'] = {'argv': unit, 'output': str(outputs / (name + '-unit'))}
with (s / 'WORKER_COMMANDS.json').open('x') as f:
    json.dump({'schema': 'source-matched-complete-root-worker-commands/v1',
               'qualified_source': '496897f9464939dc9e6b5d882a8921044bc8d452',
               'commands': commands, 'root_objects_reverified': 256,
               'root_source_changed': False, 'root_codegen_not_reexecuted': True,
               'ordinary_cargo_archive_failure_retained': True,
               'optimization': '0; correctness only, no optimized/performance admission',
               'direct_checker': checker[0], 'direct_checker_sha256': sha(Path(checker[0].split('=',1)[1]))}, f, indent=2)
    f.write('\n')
for name, item in commands.items():
    with (s / f'raw/{name}-build.stdout').open('x') as out, (s / f'raw/{name}-build.stderr').open('x') as err:
        r = subprocess.run(item['argv'], stdout=out, stderr=err)
    (s / f'raw/{name}-build.exit').write_text(str(r.returncode)+'\n')
    assert r.returncode == 0, f'{name} failed; original failure retained'
    if name.endswith('-unit'):
        with (s / f'raw/{name}-run.stdout').open('x') as out, (s / f'raw/{name}-run.stderr').open('x') as err:
            r = subprocess.run(['taskset','-c','0','timeout','120','prlimit','--as=2147483648',
                                '--fsize=134217728','--',item['output'],'--test-threads=1'],stdout=out,stderr=err)
        (s / f'raw/{name}-run.exit').write_text(str(r.returncode)+'\n')
        assert r.returncode == 0
print('Both same-source Tree/Heap callers and tests compiled against all qualified production objects.')
