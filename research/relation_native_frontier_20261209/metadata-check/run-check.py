"""One bounded metadata-only complete Root/harness check; no application run."""
from pathlib import Path
import importlib.util
import json
import os
import signal
import subprocess
import time

s = Path(__file__).resolve().parent
target = Path("/workspace/relation-native-frontier-check-build-20261209")
assert not (s / "OUTCOME.json").exists()
assert not (target / "release/build/crypto").exists()
spec = importlib.util.spec_from_file_location("capture_check", s / "capture-check.py")
capture = importlib.util.module_from_spec(spec)
spec.loader.exec_module(capture)

def resources():
    amount = int(subprocess.check_output(["du", "-sb", str(target)], text=True).split()[0])
    memory = int(Path("/sys/fs/cgroup/memory.current").read_text())
    fs = os.statvfs("/workspace")
    return amount, memory, fs.f_bavail * fs.f_frsize

with (s / "raw/source-pre.stdout").open("x") as out:
    subprocess.run(["sha256sum", "-c", str(s / "CHECK_SOURCE.sha256")], stdout=out, check=True)
initial, _, _ = resources()
env = dict(os.environ)
env.update(CARGO_TARGET_DIR=str(target), RUSTC="/home/agent/.rustup/toolchains/1.100.0-x86_64-unknown-linux-gnu/bin/rustc",
           CARGO_PROFILE_RELEASE_OPT_LEVEL="0", CARGO_PROFILE_RELEASE_LTO="off", CARGO_PROFILE_RELEASE_CODEGEN_UNITS="16",
           CARGO_PROFILE_RELEASE_DEBUG="0", CARGO_PROFILE_RELEASE_INCREMENTAL="false", CARGO_BUILD_JOBS="1",
           RUST_TEST_THREADS="1", RAYON_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
argv = ["taskset", "-c", "0", "timeout", "--signal=TERM", "--kill-after=10", "900", "prlimit",
        "--as=12884901888", "--fsize=1073741824", "--", "/home/agent/.cargo/bin/cargo",
        "--config", str(s.parent / "root256.toml"), "check", "--release", "--locked", "--offline",
        "--manifest-path", str(s.parent / "harness/Cargo.toml"), "--tests", "-j1", "--verbose"]
(s / "COMMAND.json").write_text(json.dumps({"schema": "bounded-actual-metadata-check-command/v1", "argv": argv,
    "initial_target_bytes": initial, "profile_env": {k: v for k, v in env.items() if k.startswith("CARGO_PROFILE_")},
    "metadata_only": True, "full_codegen_gate_remains_false": True}, indent=2) + "\n")
refusal = None
with (s / "raw/check.stdout").open("x") as out, (s / "raw/check.stderr").open("x") as err, (s / "raw/resources.tsv").open("x") as log:
    proc = subprocess.Popen(argv, env=env, stdout=out, stderr=err, start_new_session=True)
    (s / "raw/check.pid").write_text(str(proc.pid) + "\n")
    log.write("target_bytes\tcgroup_memory_bytes\tpersistent_free_bytes\n")
    polls = 0
    while proc.poll() is None:
        capture.capture(proc.pid)
        polls += 1
        if polls % 20 == 1:
            amount, memory, free = resources()
            log.write(f"{amount}\t{memory}\t{free}\n"); log.flush()
            if amount - initial > 6442450944 or memory > 15032385536 or free < 1073741824:
                refusal = {"target_bytes": amount, "growth_bytes": amount - initial, "memory_bytes": memory, "free_bytes": free}
                os.killpg(proc.pid, signal.SIGTERM)
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL); proc.wait()
                break
        time.sleep(0.1)
    code = proc.wait()
with (s / "raw/source-post.stdout").open("x") as out:
    post = subprocess.run(["sha256sum", "-c", str(s / "CHECK_SOURCE.sha256")], stdout=out).returncode
amount, memory, free = resources()
(s / "raw/check.exit").write_text(str(code) + "\n")
(s / "OUTCOME.json").write_text(json.dumps({"schema": "complete-crate-metadata-check-outcome/v1",
    "command_exit": code, "resource_refusal": refusal, "source_postguard_exit": post,
    "final_target_bytes": amount, "final_memory_bytes": memory, "final_free_bytes": free,
    "metadata_validation": "separate actual argv/metadata/zero-Root-object gates required",
    "native_or_application_qualification": False, "comparative_clocks": 0, "original15x_achieved": False}, indent=2) + "\n")
print("Complete-crate metadata check exit", code, "resource refusal", refusal, "source postguard", post, flush=True)
