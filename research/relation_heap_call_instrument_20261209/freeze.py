"""Freeze new no-clock callers/parents and preserve historical comparison identities."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess

s = Path(__file__).resolve().parent
old = Path('research/relation_heap_production_20261209')


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        while b := f.read(1048576):
            h.update(b)
    return h.hexdigest()


assert (s / 'raw/parent-unit.exit').read_text().strip() == '0'
assert (s / 'raw/parent-build.exit').read_text().strip() == '0'
pool = Path('/workspace/relation-heap-call-workers-20261209')
pool.mkdir(exist_ok=False)
sources = {name: Path('/workspace/relation-heap-call-parent-build-20261209/release') / name
           for name in ['root-supervised-compare','root-supervised-analyze','root-supervised-fixture','root-transport-qualify']}
for name in ['qualified-tree-worker','heap-worker']:
    assert (s / f'raw/{name}-build.exit').read_text().strip() == '0'
    assert (s / f'raw/{name}-unit-build.exit').read_text().strip() == '0'
    assert (s / f'raw/{name}-unit-run.exit').read_text().strip() == '0'
    for suffix in ['', '-unit']:
        sources[name + suffix] = Path('/workspace/relation-heap-call-native-build-20261209') / (name + suffix)
workers = {}
for name, source in sources.items():
    target = pool / name
    shutil.copy2(source, target)
    target.chmod(0o555)
    assert sha(target) == sha(source)
    workers[str(target)] = {'sha256':sha(target),'bytes':target.stat().st_size,'source':str(source)}
(s / 'WORKERS.sha256').write_text(''.join(f'{x["sha256"]}  {p}\n' for p,x in workers.items()))
historical = json.loads(Path('research/relation_scan_call_instrument_20261127/PRECALL.json').read_text())['root_comparison_workers']
assert len(historical) == 5
inputs = json.loads(Path('research/relation_scan_call_instrument_20261127/SYNTHETIC_INPUT_PINS.json').read_text())['input_sha256']
pins = {'schema':'heap-root-supervised-match-pins/v1','canonical_protocol_validation':'pending',
        'qualification_only':True,'worker_sha256':historical + [workers[str(pool/'qualified-tree-worker')]['sha256'],workers[str(pool/'heap-worker')]['sha256']],
        'historical_sha_source':'relation_scan_call_instrument_20261127/PRECALL.json root_comparison_workers',
        'historical_images_newly_checked_or_executed':False,
        'current_source_matched_images_present_and_hashed':[5,6],
        'input_sha256':inputs,'collector_sha256':workers[str(pool/'root-supervised-compare')]['sha256'],
        'qualified_production_source':'496897f9464939dc9e6b5d882a8921044bc8d452',
        'comparative_timing_admission':False,'seven_worker_optimized_performance_qualification':False}
(s / 'PINS.json').write_text(json.dumps(pins,indent=2)+'\n')
(s / 'INPUTS.sha256').write_text((old / 'PRECALL_INPUTS.sha256').read_text())
files = {Path(line.split('  ',1)[1]) for line in (old/'BUILD_SOURCE.sha256').read_text().splitlines()}
files |= set((s/'src').rglob('*.rs')) | set((s/'workers').rglob('*.rs')) | set((s/'historical').rglob('*.rs'))
files |= {s/x for x in ['Cargo.toml','Cargo.lock','PLAN.json','PARENT_SOURCE.json','LOCK_DELTA.json','WORKER_COMMANDS.json','build-workers.py','build-parent.sh','freeze.py','run-qualify.sh','WORKERS.sha256','INPUTS.sha256','PINS.json']}
(s/'SOURCE.sha256').write_text(''.join(f'{sha(p)}  {p}\n' for p in sorted(files)))
with (s/'PRECALL.json').open('x') as f:
    json.dump({'schema':'source-matched-heap-call-precall/v1','workers':workers,'source_files':len(files),
               'historical_images_not_newly_qualified':True,'old192arm_keys_kept':True,'controls':264,'heap_candidates':72,
               'prospective_clock_cells':25920,'no_clock_calls':864,'semantic_canaries':5184,
               'clock_scope':'No comparative clocks; two callers have no performance clock implementation; collector hard-refuses before clocks/files',
               'cpu':0,'numerical_threads':1,'new_cloud_compute':False,'original15x_achieved':False},f,indent=2)
    f.write('\n')
print('Eight immutable new executables/source/input pins frozen; historical identities retained without new execution claims.')
