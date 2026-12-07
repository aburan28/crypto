"""Hash recorded curve and factor-base metadata using the shared EC1 helper."""
import csv
from itertools import groupby
import json
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parents[1] / "tools"))
from curve_identity import curve_identity, digest


with (root / "evidence" / "base-records.csv").open() as handle:
    records = [{key: int(value) for key, value in row.items()} for row in csv.DictReader(handle)]
for (p, model, base), point_rows in groupby(records, key=lambda r: (r["p"],r["model"],r["base"])):
    rows = list(point_rows)
    points = [[row["x"], row["y"]] for row in rows]
    head = rows[0]
    assert [row["index"] for row in rows] == list(range(len(points)))
    field = {"characteristic":p, "degree":1, "representation":"prime",
             "modulus":p, "element_encoding":"least nonnegative integer"}
    curve = {"model":"y^2=x^3+a2*x^2+a4*x+a6", "coefficients":[head["a"],head["b"],1],
             "subgroup_order":head["r"], "cofactor":head["h"],"generator":points[0],
             "target_group":"prime-order projective elliptic subgroup"}
    record = {"p":p, "model":model, "base":base, "field":field, "curve":curve,
              "factor_base_ordered_sha256":digest(points), "factor_base_set_sha256":digest(sorted(points))}
    print(json.dumps(record | curve_identity(field, curve, "splitcover"), sort_keys=True))
