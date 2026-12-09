"""Build three source-matched callers against the newly qualified complete root."""
from pathlib import Path
import hashlib
import json
import subprocess

s=Path(__file__).resolve().parent
link=json.loads((s/'GNU_COMMANDS_V2.json').read_text())
base=link['commands']['original']['argv']
outputs=Path('/workspace/relation-native-fixed-call-native-build-20261209');outputs.mkdir(exist_ok=False)
commands={}
for name in ['tree','heap','lazy']:
    source=s/'callers/workers'/f'{name}.rs';args=list(base)
    args[args.index('--crate-name')+1]=f'source_{name}_worker'
    index=args.index('--test');args[index:index+2]=[str(source)]
    args[args.index('-o')+1]=str(outputs/name)
    args+=['--extern','relation_replay_checker='+link['direct_checker']]
    commands[name]={'argv':args,'output':str(outputs/name),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'shared_source_sha256':hashlib.sha256((s/'callers/src/matched_root_worker.rs').read_bytes()).hexdigest()}
    unit=list(args);unit+=['--test'];unit[unit.index('-o')+1]=str(outputs/(name+'-unit'))
    commands[name+'-unit']={'argv':unit,'output':str(outputs/(name+'-unit'))}
(s/'CALLER_COMMANDS.json').write_text(json.dumps({'schema':'complete-production-p53-three-source-callers/v1','source_checkpoint':json.loads((s/'SOURCE_CHECKPOINT.json').read_text())['commit'],'commands':commands,'root_all256fresh_ELF_available':True,'profile':'opt0 correctness only','ordinary_Cargo_archive_failure_retained':True,'old_worker_or_performance_profile_promotion':False},indent=2)+'\n')
for name,item in commands.items():
    with (s/f'raw/caller-{name}-build.stdout').open('x')as out,(s/f'raw/caller-{name}-build.stderr').open('x')as err:r=subprocess.run(item['argv'],stdout=out,stderr=err)
    (s/f'raw/caller-{name}-build.exit').write_text(str(r.returncode)+'\n');assert r.returncode==0
    if name.endswith('-unit'):
        with (s/f'raw/caller-{name}-run.stdout').open('x')as out,(s/f'raw/caller-{name}-run.stderr').open('x')as err:r=subprocess.run(['taskset','-c','0','timeout','120','prlimit','--as=2147483648','--fsize=134217728','--',item['output'],'--test-threads=1'],stdout=out,stderr=err)
        (s/f'raw/caller-{name}-run.exit').write_text(str(r.returncode)+'\n');assert r.returncode==0
print('Three source-matched complete-root callers and nine caller tests built/passed')
