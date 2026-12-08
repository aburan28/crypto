"""Exact Git dependency closure for literal Rust includes and explicit module paths."""
from pathlib import Path
import subprocess,hashlib,posixpath,re
revision='f13aa43879aa642f9f23e895d0d009bbb45655c4'
root=Path('/workspace/recovery-tools/wide-backend-f13-v3')
initial=['src/cryptanalysis/ic_boundary.rs','src/cryptanalysis/residual_walk.rs','src/cryptanalysis/ecbench/canonical.rs','src/binary_ecc/f2m.rs','src/ecc/mont_vt.rs','src/cryptanalysis/curve_id.rs','src/cryptanalysis/ecbench/generic.rs','src/cryptanalysis/ecbench/isolation.rs','src/cryptanalysis/ecbench/prime_mont4.rs','src/cryptanalysis/ecbench/signals.rs']
pending=list(initial);blobs={}
patterns=[r'include(?:_str|_bytes)?!\s*\(\s*"([^"]+)"',r'#\[path\s*=\s*"([^"]+)"\]']
while pending:
 name=pending.pop()
 if name in blobs:continue
 assert not name.startswith('../') and not name.startswith('/')
 data=subprocess.check_output(['git','show',revision+':'+name])
 blobs[name]=data
 if name.endswith('.rs'):
  text=data.decode()
  for pattern in patterns:
   for dep in re.findall(pattern,text):
    pending.append(posixpath.normpath(posixpath.join(posixpath.dirname(name),dep)))
records=[]
for name,data in sorted(blobs.items()):
 p=root/name
 if p.exists():assert p.read_bytes()==data,'existing frozen source differs'
 else:p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
 records.append(hashlib.sha256(data).hexdigest()+'  '+str(p)+'\n')
manifest=root/'SHA256SUMS'
if manifest.exists():assert manifest.read_text()==''.join(records)
else:manifest.write_text(''.join(records))
print(root)
print('exact Git blobs:',len(blobs))
