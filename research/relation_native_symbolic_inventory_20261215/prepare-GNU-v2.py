"""Verify complete durable Root context and prepare tools/argv; never run them."""
from pathlib import Path
import hashlib
import json
import os
import shlex
import shutil

study = Path(__file__).resolve().parent
q = Path('/workspace/crypto-native-frontier/research/relation_native_frontier_20261209/qualification-20261215')
target = Path('/dev/shm/relation-native-symbolic-inventory-Root-20261215-v2')
pre = json.loads((study/'ROOT_CODEGEN_PRECHECK_V2.json').read_text())
durable = json.loads((study/'ROOT_DURABLE_CHECKPOINT_V2.json').read_text())
assert pre['full_fresh_ELF_objects'] == 256 and pre['actual_argv_matches_declared']
assert pre['source_dependency_context_postguards_pass'] and pre['all_sampled_resource_limits_pass']
assert durable['every_archive_member_readback_bytes_modes_exact']
assert durable['all_live_files_postguard_exact'] and durable['original_floor_preserved']
assert pre['ordinary_rustc_exit'] == 1 and not pre['ordinary_rustc_archive_pass']


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''):
            h.update(block)
    return h.hexdigest()


for row in pre['files']:
    p = Path(row['path'])
    assert p.stat().st_size == row['bytes'] and sha(p) == row['sha256']
objects = [Path(row['path'])for row in pre['files']if row['path'].endswith('.rcgu.o')]
metadata, = [Path(row['path'])for row in pre['files']if row['path'].endswith('.rmeta')]
assert len(objects) == 256
gnu = target/'gnu-v2'
gnu.mkdir(exist_ok=False)
shutil.copy2(metadata,gnu/'lib.rmeta')
assert sha(gnu/'lib.rmeta') == sha(metadata)
interface = gnu/metadata.name.replace('.rmeta','.rlib')
archive = gnu/'all256-root-objects.a'
binpath = gnu/'bin'
binpath.mkdir()
for name in ['ld','ld.lld']:
    p = binpath/name
    p.open('x').write('#!/bin/sh\nset -eu\nexec /usr/bin/ld.bfd --no-keep-memory --reduce-memory-overheads "$@"\n')
    p.chmod(0o555)
link = gnu/'link.sh'
link.open('x').write('#!/bin/bash\nset -eu\nlink_args=()\nfor arg in "$@"; do\n if test "$arg" != '+shlex.quote(str(interface))+'; then link_args+=("$arg"); fi\ndone\nexec /usr/bin/cc -B '+shlex.quote(str(binpath)+'/')+' -Wl,--start-group '+shlex.quote(str(archive))+' "${link_args[@]}" -Wl,--end-group\n')
link.chmod(0o555)
prefix = ['taskset','-c','0','timeout','--signal=TERM','--kill-after=10','120',
          'prlimit','--as=2147483648','--fsize=268435456','--']
tools = {'interface':prefix+['ar','crsD',str(interface),str(gnu/'lib.rmeta')],
         'thin':prefix+['ar','crsDT',str(archive),*map(str,objects)]}
commands = {}
actual = [os.fsdecode(v)for v in (study/'root-build-v2/actual-root-argv.nul').read_bytes().split(b'\0')if v]
externs = {}
search = []
for i, arg in enumerate(actual[:-1]):
    if arg == '-L':
        search += ['-L',actual[i+1]]
    if arg == '--extern':
        name,p = actual[i+1].split('=',1)
        p = Path(p)
        if p.suffix == '.rmeta' and p.with_suffix('.rlib').exists():
            p = p.with_suffix('.rlib')
        externs[name] = p
for directory in sorted({str(p.parent)for p in externs.values()}):
    if 'dependency='+directory not in search:
        search += ['-L','dependency='+directory]
output = target/'native-build-v2'
output.mkdir()
(output/'workers').mkdir()


def rebuild(name, old, new_source=None):
    argv = old['argv'][:]
    destination = output/'workers'/name.removeprefix('worker-') if name.startswith('worker-') else output/name
    old_source = Path(old['source']) if 'source' in old else Path(next(a for a in argv if a.endswith('.rs') and Path(a).is_file()))
    reference = old
    if 'source_sha256' not in old:
        assert name.startswith('worker-') and name.endswith('-unit')
        reference = callers['commands'][name.removeprefix('worker-').removesuffix('-unit')]
        assert str(old_source) in reference['argv']
    assert sha(old_source) == reference['source_sha256']
    if 'shared_source_sha256' in reference:
        assert sha(q/'callers/src/matched_root_worker.rs') == reference['shared_source_sha256']
    source = new_source if new_source else old_source
    if new_source:
        argv[argv.index(str(old_source))] = str(source)
        argv[argv.index('--crate-name')+1] = 'native_symbolic_census'
    argv[argv.index('-o')+1] = str(destination)
    rebuilt = []
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == '-L':
            i += 2
            continue
        if a == '--extern':
            key = argv[i+1].split('=',1)[0]
            p = interface if key == 'crypto_lib' else externs[key]
            rebuilt += ['--extern',key+'='+str(p)]
            i += 2
            continue
        if a == '-C' and argv[i+1].startswith('linker='):
            rebuilt += ['-C','linker='+str(link)]
            i += 2
            continue
        rebuilt.append(a)
        i += 1
    rebuilt += ['--extern','relation_native_symbolic_inventory='+str(externs['relation_native_symbolic_inventory']),*search]
    commands[name] = {'argv':rebuilt,'source':str(source),'source_sha256':sha(source),'output':str(destination)}


native = json.loads((q/'GNU_COMMANDS_V2.json').read_text())
callers = json.loads((q/'CALLER_COMMANDS.json').read_text())
for name in ['original','pairgraph','heap','lazy']:
    rebuild('native-'+name,native['commands'][name])
for name in ['tree','heap','lazy']:
    rebuild('worker-'+name,callers['commands'][name])
    rebuild('worker-'+name+'-unit',callers['commands'][name+'-unit'])
rebuild('census',callers['commands']['tree'],study/'native-census-v1.rs')
admission = {'schema':'complete-durable-new-Root-GNU-admission/v1',
    'complete_fresh_Root_objects':256,'full_metadata_sha256':sha(metadata),
    'durable_archive_sha256':durable['archive_sha256'],
    'actual_source_profile_resource_gates_pass':True,'ordinary_rustc_archive_failure_preserved':True,
    'interface':str(interface),'thin_archive':str(archive),'linker':str(link),
    'tools':tools,'commands':commands,'old_harness_and_caller_sources_unchanged':True,
    'old_producer_checker_and_other_dependencies_reused_readonly_not_newly_qualified':True,
    'old_historical_profiles_not_promoted':True,'all_runtime_qualification_pending':True,
    'no_Root_extraction_partial_splice_fingerprint_spoof_or_Cargo_pass':True,
    'Root_3GiB_prelaunch_gate_unchanged_and_already_passed':True,
    'native_supervision_scope':'Non-Root commands only; independent conservative6GiB prelaunch guard, same15GiB physical/6GiB total growth from actual Root baseline/1GiB free floors; every original per-command AS/file/time/CPU cap retained',
    'no_comparative_clocks':True,'original15x_achieved':False}
(study/'GNU_ADMISSION_V2.json').open('x').write(json.dumps(admission,indent=2)+'\n')
nuldir = study/'native-commands-v2'
nuldir.mkdir()
for name,argv in [*tools.items(),*((name,row['argv'])for name,row in commands.items())]:
    (nuldir/(name+'.nul')).open('xb').write(b'\0'.join(os.fsencode(v)for v in argv)+b'\0')
print('All256 durable genuine objects admitted to explicit GNU tools;11 compile commands prepared, unexecuted')
