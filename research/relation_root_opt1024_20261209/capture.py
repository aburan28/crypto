"""Capture only compiler argv/profile, never environment or credentials."""
from pathlib import Path
import json
import os

s=Path(__file__).resolve().parent

def capture(group):
 names={'crypto_lib':('root',1024),'certified_relations':('algebra',16),'relation_replay_checker':('checker',16)}
 for proc in Path('/proc').iterdir():
  if not proc.name.isdigit():continue
  try:
   if proc.stat().st_uid!=os.getuid() or os.getpgid(int(proc.name))!=group:continue
   args=(proc/'cmdline').read_bytes().decode().strip('\0').split('\0')
   if '--crate-name' not in args:continue
   name=args[args.index('--crate-name')+1]
   if name not in names:continue
   label,cgu=names[name];dest=s/f'COMPILER-{label}.json'
   if dest.exists():continue
   options=[args[i+1] for i,a in enumerate(args[:-1]) if a=='-C']
   options += [a[2:] for a in args if a.startswith('-C') and len(a)>2]
   flags=[x for x in options if x.startswith(('opt-level=','codegen-units=','lto=','debuginfo=','embed-bitcode=','panic='))]
   expected='opt-level=3' in flags and f'codegen-units={cgu}' in flags and '--test' not in args
   with dest.open('x') as f:json.dump({'schema':'observed-mixed-opt3-production-compiler/v1','pid':int(proc.name),'process_group':group,'crate':name,'argv':args,'flags':flags,'root_is_libtest':False,'declared_profile_matches':expected,'features':[args[i+1] for i,a in enumerate(args[:-1]) if a=='--cfg'],'output_dir':args[args.index('--out-dir')+1],'environment_read':False},f,indent=2)
  except (FileNotFoundError,ProcessLookupError):continue
