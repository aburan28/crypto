#!/usr/bin/env python3
"""Copy exact producer values and custody metadata; no curve math/statistics."""
import hashlib
import json
import re
import sys
from pathlib import Path

raw, archive, dest = map(Path, sys.argv[1:])
dest.mkdir(parents=True, exist_ok=True)
native = json.loads((raw / "native-result.json").read_text())
candidate = json.loads((raw / "search/candidate.json").read_text())
certificate = json.loads((raw / "function-circuit-certificate.gpvec").read_text())
assert native["ell"] == candidate["ell"] and native["p"] == candidate["p"]
assert native["certified_End_conductor_target"] is None
assert native["target_Weierstrass_coefficients"] is None
assert native["independently_verified"] is False
assert native["ECDLP_measured"] is False
stages = ["build", "filter-controls", "search", "generate", "source-check", "native", "audit-copy", "replay"]
exits = {n: (raw / (n + ".exit")).read_text().strip() for n in stages}
assert all(v == "0" for v in exits.values())
assert (raw / "exit").read_text().strip() == "0"
assert (raw / "wrapper.exit").read_text().strip() == "0"
assert all(not (raw / (n + ".stderr")).read_bytes() for n in stages if n != "build")
replay = (raw / "replay.stdout").read_text().strip()
match = re.fullmatch(r"PASS120 native line/divisor recurrence and exact norm polynomials: (\d+) steps;32 independent coordinate tuples;64 altered roots rejected\. Globalcompactgeometry/End/conventionalW/endpointECDLP pending", replay)
assert match and int(match[1]) == certificate[4] == len(native["miller_program"])
assert certificate[5] == len(native["images"]) == 32 and certificate[6] == 64
evidence = {
    "schema": "conductor.compact120-qualified-construction/v1",
    "qualification_passed": True,
    "parameter_prime_bits": 120,
    "ECDLP_subgroup_bits": 32,
    "p": native["p"], "ell": native["ell"], "q": native["subgroup_order"],
    "source": native["source"], "auxiliary": native["auxiliary"], "kernel": native["kernel"],
    "source_group_order": native["source_group_order"],
    "search_survivor_index": candidate["index"],
    "native_images": certificate[5],
    "independent_miller_steps": certificate[4],
    "rejected_corrupted_roots": certificate[6],
    "native_miller_step_calls": native["total_counters"]["miller_step_calls"],
    "native_setup_counters": native["setup_counters"],
    "native_total_counters": native["total_counters"],
    "native_first_image": native["images"][0],
    "parameter_exact_GP_pass": (raw / "source-check.stdout").read_text().strip(),
    "independent_coordinate_replay": replay,
    "stage_exits": exits,
    "source_checkpoint": (raw / "checkpoint.txt").read_text(),
    "start_utc": (raw / "start-utc.txt").read_text().strip(),
    "end_utc": (raw / "end-utc.txt").read_text().strip(),
    "raw_archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
    "raw_archive_bytes": archive.stat().st_size,
    "search_binary_pin": (raw / "search-binary.sha256").read_text().strip(),
    "certified_End_conductor_target": None,
    "target_Weierstrass_coefficients": None,
    "global_proof_independent_review": "pending",
    "ECDLP_measured": False,
    "timing_admission": "none; execution receipts only, not a performance result",
    "counter_semantics": native["counter_semantics"],
    "whole_Git_custody_authorized": True,
    "S3_uploaded": False,
    "original80bit_goal_complete": False,
}
(dest / "evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
def macro(name, value):
    return "\\newcommand{\\" + name + "}{" + str(value) + "}\n"
tex = "".join(macro(k, v) for k, v in {
    "PrimeDegree": native["ell"], "PrimeField": native["p"],
    "SubgroupOrder": native["subgroup_order"], "NativeImages": certificate[5],
    "MillerSteps": certificate[4], "CorruptRoots": certificate[6],
    "MillerCalls": evidence["native_miller_step_calls"],
    "SearchIndex": candidate["index"], "RawBytes": evidence["raw_archive_bytes"],
    "RawHash": evidence["raw_archive_sha256"],
}.items())
(dest / "observed-values.tex").write_text(tex)
lines = []
for name, pair in [("Source E coefficients", native["source"]), ("Auxiliary T coefficients", native["auxiliary"]), ("Kernel K on T", native["kernel"])]:
    lines.extend([name + ":", *pair, ""])
image = native["images"][0]
for name, value in [("First source point", image["source_point"]), ("First compact image X,C,A,B", image["cover_x_c_a_b"]), ("First dual projection", image["dual_projection"])]:
    lines.extend([name + ":", *value, ""])
(dest / "coordinates.txt").write_text("\n".join(lines))
print("Copied producer/certificate literals and exact custody metadata; no curve arithmetic or statistical computation.")
