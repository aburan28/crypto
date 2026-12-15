"""Verify synthetic, encoded addition certificates and compare matched C kernels."""

import argparse
import ctypes
import itertools
import random
import statistics
import struct
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from tools.sitegen.worked.arith import ec_add, ec_neg, ec_points

PRIMES = (1019, 65519, 16777199, 2147483647)
PAIR = struct.Struct("<II")
TRIPLE = struct.Struct("<III")
INFINITY = (0xffffffff, 0xffffffff)


def encode(points, rows):
    header = PAIR.pack(len(points), len(rows))
    table = b"".join(PAIR.pack(*(q if q is not None else INFINITY)) for q in points)
    return header + table + b"".join(TRIPLE.pack(*row) for row in rows)


def reference(data, p):
    if len(data) < 8:
        return False
    count, rows = PAIR.unpack_from(data)
    end = 8 + 8 * count
    if not count or not rows or end + 12 * rows != len(data):
        return False
    points = []
    for x, y in PAIR.iter_unpack(data[8:end]):
        if (x, y) == INFINITY:
            points.append(None)
        elif x < p and y < p and (y*y - x**3 - 2*x - 3) % p == 0:
            points.append((x, y))
        else:
            return False
    for i, j, k in TRIPLE.iter_unpack(data[end:]):
        if max(i, j, k) >= count or ec_add(points[i], points[j], 2, p) != points[k]:
            return False
    return True


def compile_checks(directory, sanitize):
    target = Path(directory) / "verify.so"
    command = ["cc", "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC"]
    if sanitize:
        command.extend(["-fsanitize=undefined", "-fno-sanitize-recover=all"])
    subprocess.run([*command, str(HERE / "verify.c"), "-o", str(target)], check=True)
    lib = ctypes.CDLL(str(target))
    checks = [lib.verify_remainder, lib.verify_reciprocal]
    for check in checks:
        check.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_uint32]
        check.restype = ctypes.c_bool
    return checks


def compare(checks, data, prime, expected=None):
    answer = reference(data, prime)
    if expected is not None and answer != expected:
        raise ValueError("fixture disagrees with the affine oracle")
    for check in checks:
        if check(data, len(data), prime) != answer:
            raise ValueError(f"{check.__name__} disagrees over F_{prime}")


def correctness(checks):
    total = 0
    for p in (7, 13, 17, 19, 23, 29):
        points = [None, *ec_points(2, 3, p)]
        for triple in itertools.product(range(len(points)), repeat=3):
            data = encode([points[i] for i in triple], [(0, 1, 2)])
            compare(checks, data, p)
            total += 1
    print(f"{total} exhaustive triples")
    p = 17
    points = [None, *ec_points(2, 3, p)]
    row = (1, 0, 1)
    record = encode(points, [row])
    compare(checks, record, p, True)
    for length in range(len(record)):
        compare(checks, record[:length], p, False)
    for bad in (record + b"x", b"\xff"*8, encode([], []), encode(points, []),
                encode(points + [(0, 0)], [row]), encode(points + [(p, 0)], [row]),
                encode(points + [(0xffffffff, 0)], [row]), encode(points, [(1, 0, 2)])):
        compare(checks, bad, p, False)
    for slot in range(3):
        broken = list(row)
        broken[slot] = len(points)
        compare(checks, encode(points, [broken]), p, False)
    for i in range(len(record) * 8):
        broken = bytearray(record)
        broken[i // 8] ^= 1 << (i % 8)
        compare(checks, bytes(broken), p)
    print(f"{len(record)} truncations, {len(record) * 8} bit flips and malformed controls agree")


def random_point(rng, p):
    while True:
        x = rng.randrange(p)
        y2 = (x ** 3 + 2*x + 3) % p
        y = pow(y2, (p+1)//4, p)
        if y * y % p == y2:
            return x, y if rng.randrange(2) else -y % p


def fixture(p, kind, size, seed):
    rng = random.Random(seed + p)
    table, rows, indices = [], [], {}

    def insert(point):
        if kind == "unshared" or point not in indices:
            indices[point] = len(table)
            table.append(point)
        return indices[point]

    # A short run of public multiples gives a compact table with many different rows.
    while True:
        generator = random_point(rng, p)
        multiples = [None]
        for _ in range(512):
            multiples.append(ec_add(multiples[-1], generator, 2, p))
            if multiples[-1] is None:
                break
        if len(multiples) == 513 and multiples[-1] is not None:
            break
    if kind == "shared":
        triples = rng.sample(range(256 * 256), size)
        for code in triples:
            i, j = divmod(code, 256)
            rows.append(tuple(insert(multiples[k]) for k in (i + 1, j + 1, i + j + 2)))
    else:
        for i in range(size):
            left = random_point(rng, p)
            if kind == "exceptional":
                right = (None, left, ec_neg(left, p))[i % 3]
            else:
                right = random_point(rng, p)
            result = ec_add(left, right, 2, p)
            rows.append(tuple(insert(pt) for pt in (left, right, result)))
    return encode(table, rows)


def measure(checks, data, p, passes, count):
    samples = [[] for _ in checks]
    for step in range(passes):
        for offset in range(len(checks)):
            index = (offset + step) % len(checks)
            check = checks[index]
            start = time.perf_counter_ns()
            for _ in range(count):
                if not check(data, len(data), p):
                    raise ValueError("valid certificate rejected during timing")
            samples[index].append((time.perf_counter_ns() - start) / count)
    return [statistics.median(values) for values in samples]


def run(args, checks):
    correctness(checks)
    print("bits workload rows points bytes remainder_us reciprocal_us ratio")
    for p in PRIMES:
        for kind in ("shared", "unshared", "exceptional"):
            data = fixture(p, kind, args.rows, args.seed)
            compare(checks, data, p, True)
            points, rows = PAIR.unpack_from(data)
            bad = data[:-4] + struct.pack("<I", points)
            compare(checks, bad, p, False)
            # Change only the final answer to a different table point.
            last = struct.unpack_from("<I", data, len(data)-4)[0]
            for index in range(points):
                if PAIR.unpack_from(data, 8 + 8*index) != PAIR.unpack_from(data, 8 + 8*last):
                    compare(checks, data[:-4] + struct.pack("<I", index), p, False)
                    break
            if args.checks_only:
                continue
            base, fast = measure(checks, data, p, 15, 20)
            print(p.bit_length(), kind, rows, points, len(data),
                  f"{base/1000:.2f} {fast/1000:.2f} {base/fast:.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=int, default=8192, metavar="N")
    parser.add_argument("--seed", type=int, default=133)
    parser.add_argument("--sanitize", action="store_true")
    parser.add_argument("--checks-only", action="store_true")
    args = parser.parse_args()
    if not 1 <= args.rows <= 65536:
        parser.error("--rows must be between 1 and 65536")
    with tempfile.TemporaryDirectory() as directory:
        run(args, compile_checks(directory, args.sanitize))
