"""One declared full production-library build with immutable resource limits."""
from pathlib import Path
import hashlib
import json
import os
import signal
import subprocess
import time
from capture import capture

s=Path(__file__).resolve().parent
target=Path('/workspace/relation-root-opt1024-build-20261209')
assert not (s/'raw/build.exit').exists()
with (s/'raw/build-pre-source.stdout').open('x') as out:subprocess.run(['sha256sum','-c',str(s/'SOURCE.sha256')],stdout=out,check=True)
env=dict(os.environ)
env.update(CARGO_TARGET_DIR=str(target),RUSTC='/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc',CARGO_BUILD_JOBS='1',CARGO_PROFILE_RELEASE_OPT_LEVEL='0',CARGO_PROFILE_RELEASE_LTO='off',CARGO_PROFILE_RELEASE_CODEGEN_UNITS='16',CARGO_PROFILE_RELEASE_DEBUG='0',CARGO_PROFILE_RELEASE_INCREMENTAL='false',RUST_TEST_THREADS='1',RAYON_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
argv=['taskset','-c','0','timeout','--signal=TERM','--kill-after=10','900','prlimit','--as=10737418240','--fsize=1073741824','--','/home/agent/.cargo/bin/cargo','--config',str(s/'profile.toml'),'build','--release','--locked','--offline','--manifest-path',str(s/'harness/Cargo.toml'),'-p','crypto','--lib','--no-default-features','-j1']
with (s/'BUILD_COMMAND.json').open('x') as f:json.dump({'schema':'bounded-opt1024-build-command/v1','argv':argv,'profile_env':{k:v for k,v in env.items() if k.startswith('CARGO_PROFILE_')},'source_manifest':'SOURCE.sha256','cache_copy':'CACHE_COPY.json'},f,indent=2)
refusal=None
with (s/'raw/build.stdout').open('x') as out,(s/'raw/build.stderr').open('x') as err,(s/'raw/build.resource.tsv').open('x') as log:
 proc=subprocess.Popen(argv,stdout=out,stderr=err,env=env,start_new_session=True)
 (s/'raw/build.pid').write_text(str(proc.pid)+'\n')
 log.write('target_bytes\tcgroup_memory_bytes\tpersistent_free_bytes\n')
 while proc.poll() is None:
  capture(proc.pid)
  size=sum(p.stat().st_size for p in target.rglob('*') if p.is_file())
  memory=int(Path('/sys/fs/cgroup/memory.current').read_text())
  fs=os.statvfs('/workspace');free=fs.f_bavail*fs.f_frsize
  log.write(f'{size}\t{memory}\t{free}\n');log.flush()
  if size>1610612736 or memory>15032385536 or free<1073741824:
   refusal={'resource_refusal':True,'target_bytes':size,'cgroup_memory_bytes':memory,'persistent_free_bytes':free}
   (s/'raw/build.refusal.json').write_text(json.dumps(refusal,indent=2)+'\n')
   os.killpg(proc.pid,signal.SIGTERM)
   try:proc.wait(timeout=10)
   except subprocess.TimeoutExpired:os.killpg(proc.pid,signal.SIGKILL);proc.wait()
   break
  time.sleep(2)
 code=proc.wait()
(s/'raw/build.exit').write_text(str(code)+'\n')
with (s/'raw/build-post-source.stdout').open('x') as out:guard=subprocess.run(['sha256sum','-c',str(s/'SOURCE.sha256')],stdout=out).returncode
(s/'BUILD_OUTCOME.json').write_text(json.dumps({'schema':'full-root-opt1024-compiler-outcome/v1','exit':code,'source_postcheck_exit':guard,'resource_refusal':refusal,'normal_cargo_pass':code==0,'no_retry':True,'profile':'root3CG1024/twoalgebra3/otherdeps0/LTOoff','runtime_proof_qualification':'uncomputed','ordinary_cargo_failure_if_any_retained':True,'comparative_timing_observations':0,'original15x_achieved':False},indent=2)+'\n')
print('Bounded production compiler exit',code,'source postcheck',guard,'refusal',refusal,flush=True)
