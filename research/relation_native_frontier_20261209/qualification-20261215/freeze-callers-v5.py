"""Freeze real source-qualified images and literal pins; no timing admission."""
from pathlib import Path
import hashlib
import json
import shutil

s = Path(__file__).resolve().parent

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while block := f.read(1048576):
            h.update(block)
    return h.hexdigest()

for action in ["build", "unit"]:
    assert (s / f"raw/parent-{action}-v4.exit").read_text().strip() == "0"
for name in ["tree", "heap", "lazy"]:
    assert (s / f"raw/caller-{name}-build.exit").read_text().strip() == "0"
    assert (s / f"raw/caller-{name}-unit-run.exit").read_text().strip() == "0"

checkpoint = json.loads((s / "SOURCE_CHECKPOINT.json").read_text())
commands = json.loads((s / "CALLER_COMMANDS.json").read_text())
assert commands["source_checkpoint"] == checkpoint["commit"]
workers = Path("/workspace/relation-frontier-call-workers-20261215")
workers.mkdir(exist_ok=False)
entries = {}
for name in ["tree", "heap", "lazy", "parent"]:
    source = (Path("/workspace/relation-frontier-call-parent-build-v4-20261215/release/frontier-root-qualify")
              if name == "parent" else Path(commands["commands"][name]["output"]))
    target = workers / name
    shutil.copy2(source, target)
    target.chmod(0o555)
    assert sha(source) == sha(target)
    entries[str(target)] = {"source": str(source), "bytes": target.stat().st_size,
                            "sha256": sha(target), "frozen": True}

old = json.loads(Path("research/relation_p53_production_20261209/CALLER_PINS.json").read_text())
pins = dict(old)
pins["schema"] = "distinct-native-frontier-feature-three-worker-qualification/v1"
pins["source_checkpoint"] = checkpoint["commit"]
pins["source_worker_sha256"] = [entries[str(workers / name)]["sha256"] for name in ["tree", "heap", "lazy"]]
pins["Root_feature_context"] = "relation-native-ordered-frontier+relation-p53-fold; defaultfeaturesfalse; opt0/RootCG256/depsCG16/LTOoff"
pins["historical_worker_sha256"] = old["historical_worker_sha256"]
assert pins["historical_images_or_profiles_newly_qualified"] is False
assert pins["comparative_timing_admission"] is False
(s / "CALLER_PINS.json").write_text(json.dumps(pins, indent=2) + "\n")
(s / "CALLER_WORKERS.sha256").write_text("".join(e["sha256"] + "  " + p + "\n" for p, e in entries.items()))

paths = {Path(line.split("  ", 1)[1]) for line in (s / "CALLER_BUILD_SOURCE_SHELL.sha256").read_text().splitlines()}
for name in ["CALLER_PINS.json", "CALLER_COMMANDS.json", "CALLER_WORKERS.sha256", "SOURCE_CHECKPOINT.json", "freeze-callers-v5.py", "run-callers.sh"]:
    paths.add(s / name)
(s / "CALLER_SOURCE.sha256").write_text("".join(sha(p) + "  " + str(p) + "\n" for p in sorted(paths)))
(s / "CALLER_FREEZE.json").write_text(json.dumps({
    "schema": "explicit-p53-source-callers-frozen/v1", "source_checkpoint": checkpoint["commit"],
    "workers": entries, "all7historical_hash_values_retained": True,
    "extra_worker_Tree_and_parent_Tree_retained": True, "planned_actual_calls": 1296,
    "planned_semantic_refusals": 7776, "planned_entry_refusals": 6,
    "runtime_outcome_before_calls": "uncomputed", "no_old_profile_promotion": True,
    "comparative_timing_admission": False, "original15x_achieved": False
}, indent=2) + "\n")
print("Four real source-qualified images and prospective pins frozen; no performance admission")
