"""Compile unchanged legacy native controls and the new LazyHeap triplet worker."""
from pathlib import Path
import hashlib
import json
import subprocess

s=Path(__file__).resolve().parent
commands=json.loads((s/'GNU_COMMANDS_ROOT512.json').read_text())['commands']
for name,item in commands.items():
    assert hashlib.sha256(Path(item['source']).read_bytes()).hexdigest()==item['source_sha256']
    assert not Path(item['output']).exists()
    with (s/f'raw/v2-compile-{name}.stdout').open('x') as out,(s/f'raw/v2-compile-{name}.stderr').open('x') as err:
        r=subprocess.run(item['argv'],stdout=out,stderr=err)
    (s/f'raw/v2-compile-{name}.exit').write_text(str(r.returncode)+'\n')
    assert r.returncode==0,f'{name} compiler failed; original diagnostics retained'
print('Four complete-production native workers compiled; not yet runtime qualified')
