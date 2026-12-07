"""Materialize exact existing f13 Git blobs, no arithmetic-body rewriting."""
from pathlib import Path
import subprocess,hashlib
revision='f13aa43879aa642f9f23e895d0d009bbb45655c4'
root=Path('/workspace/recovery-tools/wide-backend-f13-v2')
paths=['src/cryptanalysis/ecbench/isolation/checked.rs','src/cryptanalysis/ic_boundary.rs','src/cryptanalysis/residual_walk.rs','src/cryptanalysis/ecbench/canonical.rs','src/binary_ecc/f2m.rs','src/ecc/mont_vt.rs','src/cryptanalysis/curve_id.rs','src/cryptanalysis/ecbench/generic.rs','src/cryptanalysis/ecbench/isolation.rs','src/cryptanalysis/ecbench/prime_mont4.rs','src/cryptanalysis/ecbench/signals.rs']
records=[]
for name in paths:
 data=subprocess.check_output(['git','show',revision+':'+name])
 p=root/name
 if p.exists():assert p.read_bytes()==data,'existing frozen source differs'
 else:p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(data)
 records.append(hashlib.sha256(data).hexdigest()+'  '+str(p)+'\n')
manifest=root/'SHA256SUMS'
if manifest.exists():assert manifest.read_text()==''.join(records)
else:manifest.write_text(''.join(records))
print(root)
