"""Verify genuine complete root codegen and prepare the existing GNU link route."""
from pathlib import Path
import hashlib
import json
import shlex
import shutil
import subprocess

s=Path(__file__).resolve().parent
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        while block:=f.read(1048576):h.update(block)
    return h.hexdigest()
context=s/'root512-build'
outcome=json.loads((context/'BUILD_OUTCOME.json').read_text())
assert outcome['command_exit']==101 and outcome['resource_refusal'] is None and outcome['final_declared_limits_pass'] and outcome['source_postcheck_exit']==0
assert 'error: failed to build archive at' in (context/'raw/build.stderr').read_text()
root_record=json.loads((context/'COMPILER-root.json').read_text())
checker_record=json.loads((context/'COMPILER-checker.json').read_text())
producer_record=json.loads((context/'COMPILER-producer.json').read_text())
assert all(r['declared_profile_matches'] for r in [root_record,checker_record,producer_record])
with (s/'raw/native-prepare-source.stdout').open('x') as f:subprocess.run(['sha256sum','-c',str(context/'BUILD_SOURCE.sha256')],stdout=f,check=True)
root=Path(root_record['output_dir']);objects=sorted(root.glob('crypto_lib-*.rcgu.o'));metadata,=root.glob('libcrypto_lib-*.rmeta')
assert len(objects)==512
launch=(context/'raw/build.pid').stat().st_mtime_ns
assert all(p.stat().st_mtime_ns>launch for p in [metadata,*objects])
for p in objects:
    with p.open('rb') as f:assert f.read(4)==b'\x7fELF'
old=json.loads(Path('research/relation_p53_production_20261209/ARCHIVE_INPUTS.json').read_text())
assert sha(metadata)!=old['files'][old['root_metadata']]['sha256']
files={str(p):{'bytes':p.stat().st_size,'sha256':sha(p)}for p in [metadata,*objects]}
(s/'ARCHIVE_INPUTS_ROOT512.json').write_text(json.dumps({'schema':'fresh-complete-production-p53-codegen/v1','source_checkpoint':json.loads((s/'SOURCE_CHECKPOINT.json').read_text())['commit'],'source_manifest':'root512-build/BUILD_SOURCE.sha256','objects':list(map(str,objects)),'root_metadata':str(metadata),'files':files,'all512objects_ELF_fresh_since_compiler_launch':True,'metadata_differs_from_baseline':True,'ordinary_Cargo_archive_exit':101,'ordinary_failure_retained':True,'root_is_non_libtest':True,'profile':'opt0/LTOoff/rootCG512/dependencyCG16/defaultfeaturesfalse/relation-native-fixed-mul+relation-p53-fold'},indent=2)+'\n')
base=Path('/workspace/relation-native-fixed-root512-gnu-production-20261209');base.mkdir(exist_ok=False)
shutil.copy2(metadata,base/'lib.rmeta');interface=base/metadata.name.replace('.rmeta','.rlib');archive=base/'libcrypto-sidecars.a'
limits=['taskset','-c','0','timeout','--signal=TERM','--kill-after=10','120','prlimit','--as=2147483648','--fsize=268435456','--']
for name,cmd in [('interface',['ar','crsD',str(interface),str(base/'lib.rmeta')]),('thin',['ar','crsDT',str(archive),*map(str,objects)])]:
    with (s/f'raw/native-{name}.stdout').open('x') as out,(s/f'raw/native-{name}.stderr').open('x') as err:r=subprocess.run(limits+cmd,stdout=out,stderr=err)
    (s/f'raw/native-{name}.exit').write_text(str(r.returncode)+'\n');assert r.returncode==0
assert subprocess.check_output(['ar','t',str(interface)],text=True).splitlines()==['lib.rmeta']
assert subprocess.check_output(['ar','p',str(interface),'lib.rmeta'])==metadata.read_bytes()
members=subprocess.check_output(['ar','t',str(archive)],text=True).splitlines();assert len(members)==512 and set(members)==set(map(str,objects))
bins=base/'bin';bins.mkdir()
for name in ['ld','ld.lld']:
    p=bins/name;p.write_text('#!/bin/sh\nset -eu\nexec /usr/bin/ld.bfd --no-keep-memory --reduce-memory-overheads "$@"\n');p.chmod(0o555)
link=base/'link.sh';link.write_text('#!/bin/bash\nset -eu\nrelation_link_args=()\nfor relation_link_arg in "$@";do\n  if test "$relation_link_arg" != '+shlex.quote(str(interface))+';then\n    relation_link_args+=("$relation_link_arg")\n  fi\ndone\nexec /usr/bin/cc -B '+shlex.quote(str(bins)+'/')+' -Wl,--start-group '+shlex.quote(str(archive))+' "${relation_link_args[@]}" -Wl,--end-group\n');link.chmod(0o555)
# Rebuild dependency paths from the actual current root compiler, never old hashes.
args=root_record['argv'];search=[];externs={}
for i,a in enumerate(args[:-1]):
    if a=='-L':search += ['-L',args[i+1]]
    if a=='--extern':
        name,path=args[i+1].split('=',1);p=Path(path)
        if p.suffix=='.rmeta' and p.with_suffix('.rlib').exists():p=p.with_suffix('.rlib')
        externs[name]=p
for name in ['certified_relations','serde_json','relation_replay_checker']:assert externs[name].is_file()
previous=json.loads(Path('research/relation_p53_production_20261209/GNU_COMMANDS_V2.json').read_text())
outputs=Path('/workspace/relation-native-fixed-root512-gnu-build-20261209');outputs.mkdir(exist_ok=False)
commands={}
for lane in ['original','pairgraph','heap','lazy']:
    old_lane=lane
    argv=list(previous['commands'][old_lane]['argv'])
    argv[argv.index('--crate-name')+1]={'original':'flat_constructor','pairgraph':'native_pairgraph','heap':'heap_replay','lazy':'lazy_replay'}[lane]
    source=s/'harness/tests'/({'original':'flat_constructor.rs','pairgraph':'native_pairgraph.rs','heap':'heap_replay.rs','lazy':'lazy_replay.rs'}[lane])
    argv[argv.index('--test')+1]=str(source)
    argv[argv.index('-o')+1]=str(outputs/lane)
    rebuilt=[];i=0
    while i<len(argv):
        if argv[i]=='-L':i+=2;continue
        if argv[i]=='--extern':
            name=argv[i+1].split('=',1)[0]
            p=interface if name=='crypto_lib' else externs[name]
            rebuilt+=['--extern',f'{name}={p}'];i+=2;continue
        if argv[i]=='-C' and i+1<len(argv) and argv[i+1].startswith('linker='):
            rebuilt+=['-C','linker='+str(link)];i+=2;continue
        rebuilt.append(argv[i]);i+=1
    rebuilt+=search
    # Preserve the known direct-dependency search fix using current actual paths.
    for directory in sorted({str(p.parent) for p in externs.values()}):
        if directory not in rebuilt: rebuilt+=['-L','dependency='+directory]
    if lane!='lazy':assert source.read_bytes()==Path(previous['commands'][lane]['source']).read_bytes()
    commands[lane]={'argv':rebuilt,'source':str(source),'source_sha256':sha(source),'output':str(outputs/lane)}
protected=[interface,archive,link,bins/'ld',bins/'ld.lld',*externs.values()]
(s/'GNU_COMMANDS_ROOT512.json').write_text(json.dumps({'schema':'fresh-production-p53-native-link-commands/v1','commands':commands,'linker':str(link),'interface':str(interface),'thin_archive':str(archive),'current_root_compiler_search_and_extern_paths_only':True,'all512genuine_objects_available':True,'ordinary_Cargo_failure_retained':True,'no_archive_fingerprint_or_source_extraction_spoof':True,'direct_checker':str(externs['relation_replay_checker']),'files':{str(p):{'bytes':p.stat().st_size,'sha256':sha(p)}for p in protected}},indent=2)+'\n')
print('512fresh ELF objects and metadata pinned; four native link commands prepared')
