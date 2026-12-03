"""ladder: let the frozen l1c1-cost prepare driver run off p = 1009 (PROTOCOL.md section 2).
Two exact substitutions, each asserted to occur once; nothing else changes.
Usage: python3 -I patch_ladder.py SRC_l1c1_cost.rs OUT.rs"""
import sys
src, out = sys.argv[1:]
s = open(src).read()
SUBS = [
    ("if p != 1009 || l >= 1u64 << 62 {", "if p > 2039 || l >= 1u64 << 62 {"),
    ("options.collection.collection.b_count = Some(1018081);", "options.collection.collection.b_count = None;"),
]
for old, new in SUBS:
    assert s.count(old) == 1, old
    s = s.replace(old, new)
open(out, "w").write(s)
print("ladder patch applied")
