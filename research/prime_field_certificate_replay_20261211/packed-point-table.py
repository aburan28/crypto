"""Compare packed and decoded immutable tables for supplied addition certificates."""

from dataclasses import dataclass
from hashlib import sha256
from itertools import product
from pathlib import Path
from random import Random
import runpy
from statistics import median
import struct
import sys
from time import perf_counter_ns
import tracemalloc

ARITHMETIC = runpy.run_path(str(Path(__file__).with_name("relation-verification.py")))
affine = ARITHMETIC["affine_check"]
cleared = ARITHMETIC["cleared_check"]
collinear = ARITHMETIC["collinear_check"]
ec_add = ARITHMETIC["ec_add"]
ec_points = ARITHMETIC["ec_points"]
on_curve = ARITHMETIC["on_curve"]

PRIMES = (1019, 65519, 16777199, 2147483647)
A, B = 2, 3
SENTINEL = (1 << 32) - 1
INFINITY = (SENTINEL, SENTINEL)
POINT = struct.Struct("<II")
ROW = struct.Struct("<III")
PARAMETERS = struct.Struct("<III")
HEADER = struct.Struct("<32sI")
MODES = ("decoded", "packed", "fused", "staged")


@dataclass(frozen=True, slots=True)
class Table:
    field: int
    identity: bytes
    points: tuple | bytes


def decode(pair):
    return None if pair == INFINITY else pair


def validated(data, p, mode):
    """Build one internal table for the fixed smooth curve and certified prime p."""
    if type(data) is not bytes or not data or len(data) % POINT.size:
        return None
    points = [] if mode == "decoded" else None
    for pair in POINT.iter_unpack(data):
        point = decode(pair)
        if not on_curve(point, A, B, p):
            return None
        if points is not None:
            points.append(point)
    digest = sha256(PARAMETERS.pack(p, A, B))
    digest.update(data)
    return Table(p, digest.digest(), data if points is None else tuple(points))


def decoded_rows(points, rows, p, check=collinear):
    count = len(points)
    for left, right, result in rows:
        if left >= count or right >= count or result >= count:
            return False
        if not check(points[left], points[right], points[result], A, p):
            return False
    return True


def packed_rows(points, rows, p):
    count = len(points) // POINT.size
    unpack = POINT.unpack_from
    for left, right, result in rows:
        if left >= count or right >= count or result >= count:
            return False
        u = decode(unpack(points, left * POINT.size))
        v = decode(unpack(points, right * POINT.size))
        w = decode(unpack(points, result * POINT.size))
        if not collinear(u, v, w, A, p):
            return False
    return True


def fused_rows(words, rows, p):
    count = len(words) // 2
    for left, right, result in rows:
        if left >= count or right >= count or result >= count:
            return False
        ui, vi, wi = 2 * left, 2 * right, 2 * result
        x1, y1 = words[ui], words[ui + 1]
        x2, y2 = words[vi], words[vi + 1]
        x3, y3 = words[wi], words[wi + 1]
        if (x1 != SENTINEL and x2 != SENTINEL and x3 != SENTINEL
                and x1 != x2 and x1 != x3 and x2 != x3):
            if ((y2 - y1) * (x3 - x1) + (y3 + y1) * (x2 - x1)) % p:
                return False
        elif not cleared(decode((x1, y1)), decode((x2, y2)), decode((x3, y3)), A, p):
            return False
    return True


def replay(data, certificates, p, mode, *, oracle=False):
    table = validated(data, p, mode)
    if table is None:
        return False
    return verify(table, certificates, mode, oracle=oracle)


def verify(table, certificates, mode, *, oracle=False):
    p, points = table.field, table.points
    if mode == "staged":
        points = tuple(decode(pair) for pair in POINT.iter_unpack(points))
        check_rows = decoded_rows
    elif mode == "decoded":
        check_rows = decoded_rows
    elif mode == "fused" and sys.byteorder == "little":
        points = memoryview(points).cast("I")
        check_rows = fused_rows
    else:
        check_rows = packed_rows
    for certificate in certificates:
        if type(certificate) is not bytes or len(certificate) < HEADER.size:
            return False
        identity, count = HEADER.unpack_from(certificate)
        if identity != table.identity or not count or HEADER.size + count * ROW.size != len(certificate):
            return False
        rows = ROW.iter_unpack(memoryview(certificate)[HEADER.size:])
        accepted = (decoded_rows(points, rows, p, affine) if oracle
                    else check_rows(points, rows, p))
        if not accepted:
            return False
    return bool(certificates)


def encode_points(points):
    return b"".join(POINT.pack(*(INFINITY if pt is None else pt)) for pt in points)


def encode_rows(identity, rows):
    return HEADER.pack(identity, len(rows)) + b"".join(ROW.pack(*row) for row in rows)


def fixture(p, seed):
    rng = Random(p + seed)
    while True:
        x = rng.randrange(p)
        rhs = (x**3 + A*x + B) % p
        y = pow(rhs, (p + 1) // 4, p)
        if y*y % p != rhs:
            continue
        point = (x, y)
        points = [None]
        for _ in range(512):
            multiple = ec_add(points[-1], point, A, p)
            if multiple is None:
                break
            points.append(multiple)
        if len(points) == 513:
            break
    data = encode_points(points)
    identity = validated(data, p, "packed").identity
    records = []
    for _ in range(16):
        pairs = (divmod(code, 256) for code in rng.sample(range(256**2), 512))
        records.append(encode_rows(identity, [(i+1, j+1, i+j+2) for i,j in pairs]))
    return data, records


def compare(data, records, p, expected):
    assert replay(data, records, p, "decoded", oracle=True) == expected
    for mode in MODES:
        assert replay(data, records, p, mode) == expected, (p, mode)


def certify():
    cases = 0
    for p in (7, 13, 17, 19, 23):
        points = [None, *ec_points(A, B, p)]
        data = encode_points(points)
        identity = validated(data, p, "packed").identity
        for row in product(range(len(points)), repeat=3):
            expected = affine(*(points[i] for i in row), A, p)
            compare(data, [encode_rows(identity, [row])], p, expected)
            cases += 1

    p = 17
    data = encode_points([None, ec_points(A, B, p)[0]])
    identity = validated(data, p, "packed").identity
    good = encode_rows(identity, [(0, 1, 1)] * 2)
    for end in range(len(good)):
        compare(data, [good[:end]], p, False)
    for bad in (good + b"\0", encode_rows(identity, []), bytes(32) + good[32:],
                good[:-ROW.size] + ROW.pack(0, 2, 0),
                good[:-ROW.size] + ROW.pack(0, 1, 0), bytearray(good)):
        compare(data, [bad], p, False)
    for bad in (b"", data[:-1], data + POINT.pack(SENTINEL, 0),
                data + POINT.pack(p, 0), data + POINT.pack(0, 0), bytearray(data),
                data + POINT.pack(*INFINITY)):
        compare(bad, [good], p, False)
    compare(data, [good], p, True)
    print(f"{cases} exhaustive triples and malformed-input controls agree with the affine oracle")


def size(table):
    """Count unique retained CPython objects, including the byte backing store."""
    objects = [table, table.points, table.identity, table.field]
    if isinstance(table.points, tuple):
        for point in table.points:
            objects.append(point)
            if point is not None:
                objects.extend(point)
    return sum(sys.getsizeof(obj) for obj in {id(obj): obj for obj in objects}.values())


def extra_peak(data, records, p, mode):
    tracemalloc.start()
    try:
        assert replay(data, records, p, mode)
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def measure(data, records, p):
    timings = {mode: [] for mode in MODES}
    for repeat in range(15):
        for mode in MODES[repeat % len(MODES):] + MODES[:repeat % len(MODES)]:
            start = perf_counter_ns()
            accepted = replay(data, records, p, mode)
            elapsed = perf_counter_ns() - start
            assert accepted
            timings[mode].append(elapsed)
    return {mode: median(times) for mode, times in timings.items()}


if __name__ == "__main__":
    certify()
    print("bits seed layout median_ms throughput_vs_decoded retained_bytes extra_peak_bytes")
    for p in PRIMES:
        for seed in (133, 134, 135):
            data, records = fixture(p, seed)
            compare(data, records, p, True)
            runtimes = measure(data, records, p)
            for mode in MODES:
                print(p.bit_length(), seed, mode, f"{runtimes[mode]/1e6:.4f}",
                      f"{runtimes['decoded']/runtimes[mode]:.4f}", size(validated(data, p, mode)),
                      extra_peak(data, records, p, mode))
