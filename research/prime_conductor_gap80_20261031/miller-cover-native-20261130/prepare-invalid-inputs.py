"""Administrative copies of the checked fixture with fixed malformed fields."""
import copy
import json
import sys
from pathlib import Path

source, out = map(Path, sys.argv[1:])
v = json.loads(source.read_text())
for name in ("source", "kernel", "square-twist", "unknown-key", "subgroup"):
    bad = copy.deepcopy(v)
    if name == "source":
        bad["points"][0] = ["0", "0"]
    elif name == "kernel":
        bad["kernel"] = ["0", "0"]
    elif name == "square-twist":
        bad["d"] = "1"
    elif name == "unknown-key":
        bad["unexpected_key"] = "reject this field"
    else:
        bad["subgroup_order"] = "44"
    path = out / ("invalid-" + name + ".json")
    if path.exists():
        raise SystemExit("refuse to overwrite malformed input")
    path.write_text(json.dumps(bad, indent=2) + "\n")
