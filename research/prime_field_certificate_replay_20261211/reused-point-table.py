"""Benchmark reuse of an immutable, validated synthetic point table."""

from dataclasses import dataclass
import hashlib
from pathlib import Path
import random
import runpy
import statistics
import struct
import sys
import time

WORKED = runpy.run_path(str(Path(__file__).with_name("relation-verification.py")))
on_curve = WORKED["on_curve"]
ec_add = WORKED["ec_add"]
collinear_check = WORKED["collinear_check"]

POINT = struct.Struct("<II")
ROW = struct.Struct("<III")
COUNT = struct.Struct("<I")
HEADER_SIZE = 32 + COUNT.size
INFINITY = (0xffffffff, 0xffffffff)
PRIMES = (1019, 65519, 16777199, 2147483647)
A, B = 2, 3


@dataclass(frozen=True, slots=True)
class ValidatedTable:
    points: tuple
    identifier: bytes
    prime: int


def validate_table(data, p):
    """Decode canonical members of the fixed curve over externally certified p."""
    if type(data) is not bytes or not data or len(data) % POINT.size:
        return None
    points = []
    for encoded in POINT.iter_unpack(data):
        point = None if encoded == INFINITY else encoded
        if not on_curve(point, A, B, p):
            return None
        points.append(point)
    digest = hashlib.sha256(struct.pack("<III", p, A, B))
    digest.update(data)
    return ValidatedTable(tuple(points), digest.digest(), p)


def verify_rows(table, data, checker=collinear_check):
    if table is None or type(data) is not bytes or len(data) < HEADER_SIZE:
        return False
    count, = COUNT.unpack_from(data, 32)
    if not count or HEADER_SIZE + count * ROW.size != len(data) or data[:32] != table.identifier:
        return False
    points = table.points
    for a, b, c in ROW.iter_unpack(memoryview(data)[HEADER_SIZE:]):
        if max(a, b, c) >= len(points):
            return False
        if not checker(points[a], points[b], points[c], A, table.prime):
            return False
    return True


def cold(data, records, p):
    return all(verify_rows(validate_table(data, p), record) for record in records)


def shared(data, records, p):
    table = validate_table(data, p)
    return all(verify_rows(table, record) for record in records)


def fixture(p, seed, rows_per_record):
    rng = random.Random(p + seed)
    while True:
        x = rng.randrange(p)
        rhs = (x**3 + A*x + B) % p
        y = pow(rhs, (p+1)//4, p)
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
    data = b"".join(POINT.pack(*(pt if pt is not None else INFINITY)) for pt in points)
    identifier = validate_table(data, p).identifier
    records = []
    for _ in range(16):
        codes = rng.sample(range(256**2), rows_per_record)
        rows = []
        for code in codes:
            a, b = divmod(code, 256)
            rows.append(ROW.pack(a+1, b+1, a+b+2))
        records.append(identifier + COUNT.pack(len(rows)) + b"".join(rows))
    return data, records


def certify(data, records, p):
    table = validate_table(data, p)
    for record in records:
        assert verify_rows(table, record, lambda a, b, c, ca, cp: ec_add(a,b,ca,cp) == c)
        assert verify_rows(table, record)
    valid = records[0]
    invalid = [valid[1:], valid + b"\0", valid[:32], valid[:-ROW.size],
               bytes([valid[0] ^ 1]) + valid[1:],
               valid[:-ROW.size] + ROW.pack(0, 1, 2),
               valid[:-ROW.size] + ROW.pack(0, len(table.points), 0)]
    for record in invalid:
        assert not verify_rows(table, record)
    # The second encoding remains valid, but its identity is different.
    alternate = data + POINT.pack(*INFINITY)
    assert validate_table(alternate, p) is not None
    assert not shared(alternate, records, p)
    assert not shared(data + POINT.pack(p, 1), records, p)
    assert not shared(data + POINT.pack(0xffffffff, 1), records, p)
    assert not shared(data[:-1], records, p)
    assert not shared(bytearray(data), records, p)
    assert not verify_rows(table, bytearray(valid))
    return table


def retained(table):
    """CPython object sizes, counting shared small integers only once."""
    objects = [table, table.identifier, table.points, table.prime]
    for point in table.points:
        objects.append(point)
        if point is not None:
            objects.extend(point)
    return sum(sys.getsizeof(obj) for obj in {id(obj): obj for obj in objects}.values())


def time_pair(data, records, p):
    methods = (cold, shared)
    times = [[], []]
    for repeat in range(11):
        for idx in (repeat % 2, 1 - repeat % 2):
            start = time.perf_counter_ns()
            accepted = methods[idx](data, records, p)
            elapsed = time.perf_counter_ns() - start
            assert accepted
            times[idx].append(elapsed)
    return [statistics.median(samples) / 1e6 for samples in times]


if __name__ == "__main__":
    print("bits seed rows_per_cert certs cold_ms shared_ms ratio retained_bytes")
    for p in PRIMES:
        for seed in (133, 134, 135):
            for rows in (64, 512, 8192):
                data, records = fixture(p, seed, rows)
                table = certify(data, records, p)
                for count in (1, 16):
                    base, reuse = time_pair(data, records[:count], p)
                    print(f"{p.bit_length()} {seed} {rows} {count} {base:.4f} {reuse:.4f} "
                          f"{base/reuse:.4f} {retained(table)}")
