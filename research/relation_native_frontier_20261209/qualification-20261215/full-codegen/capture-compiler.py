"""Capture actual compiler argv/profile only, without reading any environment."""
from pathlib import Path
import json
import os

s=Path(__file__).resolve().parent
def capture(group):
    names={'crypto_lib':('root',256),'relation_replay_checker':('checker',16),'certified_relations':('producer',16)}
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():continue
        try:
            pid=int(proc.name)
            if proc.stat().st_uid!=os.getuid() or os.getpgid(pid)!=group:continue
            args=(proc/'cmdline').read_bytes().decode().strip('\0').split('\0')
            if '--crate-name' not in args:continue
            crate=args[args.index('--crate-name')+1]
            if crate not in names:continue
            label,cgu=names[crate];dest=s/f'COMPILER-{label}.json'
            if dest.exists():continue
            opts=[args[i+1] for i,a in enumerate(args[:-1]) if a=='-C']
            opts += [a[2:] for a in args if a.startswith('-C') and len(a)>2]
            flags=[a for a in opts if a.startswith(('opt-level=','codegen-units=','lto=','debuginfo=','embed-bitcode=','panic='))]
            levels=[a for a in flags if a.startswith('opt-level=')]
            cfg=[args[i+1] for i,a in enumerate(args[:-1]) if a=='--cfg']
            matches=all(a=='opt-level=0' for a in levels) and f'codegen-units={cgu}' in flags and '--test' not in args and {a for a in cfg if a.startswith('feature=')} == {'root':{'feature=\"relation-p53-fold\"','feature=\"relation-native-ordered-frontier\"'},'checker':set(),'producer':{'feature=\"p53-fold\"','feature=\"native-ordered-frontier\"'}}[label]
            dest.write_text(json.dumps({'schema':'observed-full-production-opt0-compiler/v1','pid':pid,'process_group':group,'crate':crate,'argv':args,'flags':flags,'features':cfg,'root_is_libtest':'--test'in args,'optimization_level':'0'if not levels else levels[-1].split('=',1)[1],'opt_option_omitted_defaults_zero':not levels,'declared_profile_matches':matches,'output_dir':args[args.index('--out-dir')+1],'environment_read':False},indent=2)+'\n')
        except (FileNotFoundError,ProcessLookupError):continue

if __name__=='__main__':capture(int((s/'raw/build.pid').read_text()))
