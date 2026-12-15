"""Record compiler argv and metadata emission only; never read environments."""
from pathlib import Path
import json
import os

s = Path(__file__).resolve().parent
roles = {
    "crypto_lib": ("root", {"relation-native-ordered-frontier", "relation-p53-fold"}),
    "certified_relations": ("producer", {"native-ordered-frontier", "p53-fold"}),
    "relation_replay_checker": ("checker", set()),
}

def capture(group):
    for proc in Path("/proc").iterdir():
        if not proc.name.isdigit():
            continue
        try:
            pid = int(proc.name)
            if proc.stat().st_uid != os.getuid() or os.getpgid(pid) != group:
                continue
            argv = (proc / "cmdline").read_bytes().decode().strip("\0").split("\0")
            if "--crate-name" not in argv:
                continue
            crate = argv[argv.index("--crate-name") + 1]
            if crate not in roles:
                continue
            role, expected = roles[crate]
            output = s / f"COMPILER-{role}.json"
            if output.exists():
                continue
            cfg = [argv[i + 1] for i, a in enumerate(argv[:-1]) if a == "--cfg"]
            features = {x[9:-1] for x in cfg if x.startswith('feature="')}
            flags = [argv[i + 1] for i, a in enumerate(argv[:-1]) if a == "-C"]
            flags += [a[2:] for a in argv if a.startswith("-C") and len(a) > 2]
            emit = next((a.split("=", 1)[1] for a in argv if a.startswith("--emit=")), None)
            if emit is None and "--emit" in argv:
                emit = argv[argv.index("--emit") + 1]
            emitted = set((emit or "").split(","))
            zero = all(x == "opt-level=0" for x in flags if x.startswith("opt-level="))
            match = features == expected and "--test" not in argv and zero and emitted == {"dep-info", "metadata"}
            output.write_text(json.dumps({
                "schema": "actual-complete-crate-metadata-compiler/v1",
                "pid": pid, "process_group": group, "crate": crate, "argv": argv,
                "features": sorted(features), "codegen_flags_observed": flags,
                "emit": sorted(emitted), "Root_test_or_machine_code": "--test" in argv or bool(emitted & {"obj", "link", "llvm-ir", "llvm-bc", "asm"}),
                "metadata_context_matches": match, "codegen_partition_qualification": False,
                "output_dir": argv[argv.index("--out-dir") + 1],
                "environment_read": False,
            }, indent=2) + "\n")
        except (FileNotFoundError, ProcessLookupError):
            continue
