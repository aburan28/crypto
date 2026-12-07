"""Administrative JSON-to-GP literal copy; all mathematical comparisons use GP."""
import json
import re
import sys
from pathlib import Path

native, output = map(Path, sys.argv[1:])
if output.exists():
    raise SystemExit("refuse to overwrite audit vector")
v = json.loads(native.read_text())
assert v["schema"] == "conductor.miller-cover-prototype-output/v1"
assert v["p"] == "43" and v["ell"] == "3"
assert v["certified_End_conductor_target"] is None
assert v["target_Weierstrass_coefficients"] is None
assert v["independently_verified"] is False
assert v["ECDLP_measured"] is False
assert v["original80bit_goal_complete"] is False
assert len(v["images"]) == 42
rows = []
for row in v["images"]:
    values = row["source_point"] + row["cover_x_c_a_b"]
    assert len(values) == 6
    assert all(isinstance(x, str) and re.fullmatch(r"[0-9]+", x) for x in values)
    rows.append("[" + ",".join(values) + "]")
output.write_text("native_rows=[" + ",".join(rows) + "];\n")
