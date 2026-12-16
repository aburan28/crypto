"""One bounded complete opt0 production compile; no clocks or performance model."""
from pathlib import Path
import json
import os
import signal
import subprocess
import time
import importlib.util

s=Path(__file__).resolve().parent
# New algorithm source context: the old cold gate stays closed.
prebuild=json.loads((s/'PREBUILD_GATE.json').read_text())
assert prebuild['allow_new_algorithm_Root_spawn'] is True
metadata_validation=json.loads((s.parents[1]/'metadata-check/VALIDATION.json').read_text())
assert metadata_validation['check_exit']==0 and metadata_validation['Root_machine_code_or_archive_files']==0
assert int(Path('/sys/fs/cgroup/memory.current').read_text())<=3221225472
spec=importlib.util.spec_from_file_location('profile_capture',s/'capture-compiler.py')
capture_module=importlib.util.module_from_spec(spec);spec.loader.exec_module(capture_module)
target=Path('/workspace/relation-native-frontier-root-build-20261209')
assert not (s/'raw/build.exit').exists()
assert not (target/'release/build/crypto').exists()
def size():return int(subprocess.check_output(['du','-sb',str(target)],text=True).split()[0])
def resources():
    fs=os.statvfs('/workspace')
    return size(),int(Path('/sys/fs/cgroup/memory.current').read_text()),fs.f_bavail*fs.f_frsize
with (s/'raw/build-pre-source.stdout').open('x') as f:subprocess.run(['sha256sum','-c',str(s/'BUILD_SOURCE.sha256')],stdout=f,check=True)
initial=size()
env=dict(os.environ)
env.update(CARGO_TARGET_DIR=str(target),RUSTC='/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc',CARGO_PROFILE_RELEASE_OPT_LEVEL='0',CARGO_PROFILE_RELEASE_LTO='off',CARGO_PROFILE_RELEASE_CODEGEN_UNITS='16',CARGO_PROFILE_RELEASE_DEBUG='0',CARGO_PROFILE_RELEASE_INCREMENTAL='false',CARGO_BUILD_JOBS='1',RUST_TEST_THREADS='1',RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
argv=['taskset','-c','0','timeout','--signal=TERM','--kill-after=10','900','prlimit','--as=12884901888','--fsize=1073741824','--','/home/agent/.cargo/bin/cargo','--config',str(s/'root256.toml'),'test','--release','--locked','--offline','--manifest-path',str(s.parents[1]/'harness/Cargo.toml'),'--tests','--no-run','-j1']
(s/'BUILD_COMMAND.json').write_text(json.dumps({'schema':'bounded-production-p53-build-command/v1','argv':argv,'source_manifest':'BUILD_SOURCE.sha256','initial_target_du_bytes':initial,'profile_env':{k:v for k,v in env.items() if k.startswith('CARGO_PROFILE_')},'cache':'CACHE_COPY.json'},indent=2)+'\n')
launch_memory=int(Path('/sys/fs/cgroup/memory.current').read_text())
if launch_memory>3221225472:
    (s/'LAUNCH_REFUSAL.json').write_text(json.dumps({'schema':'native-frontier-Root-prelaunch-memory-refusal/v1','current_memory_bytes':launch_memory,'maximum_bytes':3221225472,'Root_compiler_spawned':False,'old_cold_context_stays_closed':True},indent=2)+'\n')
    raise SystemExit('New Root context refused before compiler launch: current memory exceeds frozen3GiB condition')
refusal=None
with (s/'raw/build.stdout').open('x') as out,(s/'raw/build.stderr').open('x') as err,(s/'raw/build.resource.tsv').open('x') as log:
    proc=subprocess.Popen(argv,stdout=out,stderr=err,env=env,start_new_session=True)
    (s/'raw/build.pid').write_text(str(proc.pid)+'\n')
    log.write('target_du_bytes\tcgroup_memory_bytes\tpersistent_free_bytes\n')
    monitor_poll=0
    while proc.poll() is None:
        capture_module.capture(proc.pid)
        monitor_poll+=1
        if monitor_poll%20!=1:
            time.sleep(0.1)
            continue
        amount,memory,free=resources();log.write(f'{amount}\t{memory}\t{free}\n');log.flush()
        if amount-initial>6442450944 or memory>15032385536 or free<1073741824:
            refusal={'target_du_bytes':amount,'growth_bytes':amount-initial,'cgroup_memory_bytes':memory,'persistent_free_bytes':free}
            (s/'raw/build.refusal.json').write_text(json.dumps(refusal,indent=2)+'\n')
            os.killpg(proc.pid,signal.SIGTERM)
            try:proc.wait(timeout=10)
            except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL);proc.wait()
            break
        time.sleep(0.1)
    code=proc.wait()
amount,memory,free=resources();final_pass=amount-initial<=6442450944 and memory<=15032385536 and free>=1073741824
(s/'raw/build.exit').write_text(str(code)+'\n')
with (s/'raw/build-post-source.stdout').open('x') as f:guard=subprocess.run(['sha256sum','-c',str(s/'BUILD_SOURCE.sha256')],stdout=f).returncode
(s/'BUILD_OUTCOME.json').write_text(json.dumps({'schema':'complete-production-p53-build-outcome/v1','command_exit':code,'normal_Cargo_pass':code==0,'resource_refusal':refusal,'final_declared_limits_pass':final_pass,'final_target_du_bytes':amount,'final_growth_bytes':amount-initial,'final_memory_bytes':memory,'final_free_bytes':free,'source_postcheck_exit':guard,'fresh_codegen_qualification':'requires separate literal complete-object/metadata check','runtime_qualification':'uncomputed','one_attempt':True,'no_cap_changes':True,'comparative_timing_observations':0,'original15x_achieved':False},indent=2)+'\n')
print('Full production compiler exit',code,'source guard',guard,'resource refusal',refusal,flush=True)
