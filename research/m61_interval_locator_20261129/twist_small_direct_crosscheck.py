"""Independent direct-addition check of optimized M61 twist pair-x census.

Run: python3 m61_twist_small_direct_crosscheck.py
Compiles the C++ census in a temporary directory, then compares exact counts
and every optimized pair-sum x with affine group addition at X=18,24,40.
"""

from collections import defaultdict
from pathlib import Path
import subprocess
import tempfile

from curve_ops import add, neg, sqrt_mod


P = (1 << 61) - 1
SOURCE = Path(__file__).with_name("twist_short_zero_census.cpp")


def direct_counts(bound):
    points = []
    rational = 0
    for x in range(bound):
        f = (x**3 - 3 * x + 40) % P
        z = sqrt_mod(-f, P)
        if z is None:
            rational += 1
        else:
            assert sqrt_mod(f, P) is None
            points.append((x, (-x % P, z)))
    x_to_index = {point[0]: i for i, (_, point) in enumerate(points)}
    records = defaultdict(list)
    triple_hits = 0
    for i, (x, left) in enumerate(points):
        for j in range(i + 1, len(points)):
            z, right_canonical = points[j]
            invden = pow(left[0] - right_canonical[0], -1, P)
            for branch in (0, 1):
                right = right_canonical if branch == 0 else neg(right_canonical, P)
                pair = add(left, right, P)
                assert pair is not None
                slope = (right[1] - left[1]) * (-invden) % P
                optimized_x = (slope * slope - left[0] - right[0]) % P
                assert optimized_x == pair[0]
                k = x_to_index.get(pair[0])
                if k is not None and k not in (i, j):
                    triple_hits += 1
                records[pair[0]].append((i, j))
    disjoint = 0
    groups = 0
    for witnesses in records.values():
        if len(witnesses) > 1:
            groups += 1
        for k, a in enumerate(witnesses):
            for b in witnesses[k + 1 :]:
                if len({*a, *b}) == 4:
                    disjoint += 1
    return rational, len(points), sum(map(len, records.values())), len(records), groups, triple_hits, disjoint


def cpp_counts(executable, bound):
    lines = subprocess.run([str(executable), str(bound)], check=True,
                           capture_output=True, text=True).stdout.splitlines()
    assert len(lines) == 3, lines
    values = {}
    for line in lines:
        words = line.split()
        values.update({key: int(value) for key, value in zip(words[::2], words[1::2])})
    assert values["p"] == P and values["bound"] == bound
    return (
        values["rational_x"], values["nonliftable_x"],
        values["twist_pair_x_records"], values["distinct_pair_x"],
        values["collision_groups"], values["distinct_x_triple_zero_hits"],
        values["disjoint_x_quadruple_zero_collisions"],
    )


def main():
    with tempfile.TemporaryDirectory(prefix="m61_twist_check_") as tmp:
        executable = Path(tmp) / "census"
        subprocess.run(["g++", "-O3", "-std=c++20", str(SOURCE), "-o", str(executable)],
                       check=True, capture_output=True, text=True)
        for bound in (18, 24, 40):
            direct = direct_counts(bound)
            optimized = cpp_counts(executable, bound)
            assert direct == optimized, (bound, direct, optimized)
            print("bound", bound, "rational", direct[0], "twist", direct[1],
                  "pair_records", direct[2], "distinct_pair_x", direct[3],
                  "triple_hits", direct[5], "disjoint_quadruple_collisions", direct[6],
                  "all_pair_x_and_counts_match", True)


if __name__ == "__main__":
    main()
