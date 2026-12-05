"""Compare pre-fix and post-fix driver rows per (relation, bits).

Usage: compare_rows.py rows_prefix.json rows_postfix.json

A row is "identical" when every structural field that the fix could touch
is equal; timing and random-sample fields are ignored.  Prints one line per
row and a summary of the relations whose circuits changed.
"""
import json
import sys

# Fields that depend only on the circuit.  Heuristic search fields (min-fill,
# min-degree, MMD+, the resulting lower/upper bounds, timings) vary between
# two runs of the same binary and are reported, not compared.
STRUCTURAL = (
    "vertices",
    "edges",
    "core_edges",
    "core_variables",
    "primal_edges",
    "interface_bits",
    "free_bits",
    "lower_bound_clique",
    "max_arity",
)


def load(path):
    with open(path) as handle:
        rows = json.load(handle)
    table = {}
    for row in rows:
        table[(row.get("relation"), row.get("bits"))] = row
    return table


def structural(row):
    return {k: row.get(k) for k in STRUCTURAL}


def main():
    prefix = load(sys.argv[1])
    postfix = load(sys.argv[2])
    changed = {}
    heuristic_only = 0
    for key in sorted(prefix, key=lambda k: (str(k[0]), k[1] or 0)):
        before, after = prefix.get(key), postfix.get(key)
        if before is None or after is None:
            print(f"{key}: missing in {'post-fix' if after is None else 'pre-fix'}")
            continue
        diffs = [
            k for k in STRUCTURAL if structural(before).get(k) != structural(after).get(k)
        ]
        vb = (before.get("validation") or {}).get("passed")
        va = (after.get("validation") or {}).get("passed")
        if diffs:
            changed.setdefault(key[0], []).append(key[1])
        flag = "CHANGED" if diffs else "same"
        print(
            f"{flag:7} {key[0]:<18} b={key[1]:<3} vertices {before.get('vertices')} -> "
            f"{after.get('vertices')}  edges {before.get('edges')} -> {after.get('edges')}  "
            f"validation {vb} -> {va}"
            + (f"  diff: {diffs}" if diffs else "")
        )
    print()
    print("relations whose circuits changed:", changed if changed else "none")
    print(f"rows compared: {len(prefix)}")


if __name__ == "__main__":
    main()
