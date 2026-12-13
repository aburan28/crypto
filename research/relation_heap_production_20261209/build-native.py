"""Compile all unchanged legacy tests and the new native checker parity test."""
from pathlib import Path
import hashlib
import json
import subprocess

s = Path(__file__).resolve().parent
commands = json.loads((s / 'GNU_COMMANDS.json').read_text())['commands']
for lane in ['original', 'pairgraph', 'heap']:
    item = commands[lane]
    assert hashlib.sha256(Path(item['source']).read_bytes()).hexdigest() == item['source_sha256']
    assert not Path(item['output']).exists()
    with (s / f'raw/compile-{lane}.stdout').open('x') as out, (s / f'raw/compile-{lane}.stderr').open('x') as err:
        r = subprocess.run(item['argv'], stdout=out, stderr=err)
    (s / f'raw/compile-{lane}.exit').write_text(str(r.returncode) + '\n')
    assert r.returncode == 0, f'{lane} compile failed, original diagnostics retained'
print('Three actual full-production native test workers compiled; runtime not yet qualified.')
