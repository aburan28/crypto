"""Compare exact replay of 16-bit and 32-bit point indices on synthetic inputs."""

import itertools
from pathlib import Path
import random
import runpy
import statistics
import struct
import time
import tracemalloc

WORKED = runpy.run_path(str(Path(__file__).with_name("relation-verification.py")))
ec_add = WORKED["ec_add"]
ec_points = WORKED["ec_points"]
on_curve = WORKED["on_curve"]
collinear_check = WORKED["collinear_check"]

PRIMES = (1019, 65519, 16777199, 2147483647)
HEADER = struct.Struct("<BII")
POINT = struct.Struct("<II")
ROWS = {2: struct.Struct("<HHH"), 4: struct.Struct("<III")}
INFINITY = (2**32 - 1,) * 2
NARROW_CAPACITY = 2**16


def encode(points, rows, width=None):
    if width is None:
        width = 2 if len(points) <= NARROW_CAPACITY else 4
    if width not in ROWS or not points or not rows or (width == 2 and len(points) > NARROW_CAPACITY):
        raise ValueError("point count and index width are incompatible")
    row_format = ROWS[width]
    return b"".join((
        HEADER.pack(width, len(points), len(rows)),
        b"".join(POINT.pack(*(INFINITY if point is None else point)) for point in points),
        b"".join(row_format.pack(*row) for row in rows),
    ))


def verify(data, p, relation=collinear_check):
    """Verify supplied rows on the fixed smooth curve with externally certified p."""
    if len(data) < HEADER.size:
        return False
    width, count, rows = HEADER.unpack_from(data)
    row_format = ROWS.get(width)
    if row_format is None or not count or not rows or (width == 2 and count > NARROW_CAPACITY):
        return False
    end = HEADER.size + POINT.size * count
    if end + row_format.size * rows != len(data):
        return False

    view = memoryview(data)
    points = []
    for encoded in POINT.iter_unpack(view[HEADER.size:end]):
        point = None if encoded == INFINITY else encoded
        if not on_curve(point, 2, 3, p):
            return False
        points.append(point)
    for left, right, result in row_format.iter_unpack(view[end:]):
        if left >= count or right >= count or result >= count:
            return False
        if not relation(points[left], points[right], points[result], 2, p):
            return False
    return True


def affine(left, right, result, a, p):
    return ec_add(left, right, a, p) == result


def certify():
    checks = 0
    for p in (7, 13, 17):
        points = [None, *ec_points(2, 3, p)]
        for row in itertools.product(range(len(points)), repeat=3):
            expected = affine(*(points[index] for index in row), 2, p)
            for width in ROWS:
                assert verify(encode(points, [row], width), p) == expected
                checks += 1
    point = ec_points(2, 3, 17)[0]
    for count in (65535, 65536, 65537):
        points = [None] * (count - 1) + [point]
        data = encode(points, [(0, count - 1, count - 1)])
        width, _, _ = HEADER.unpack_from(data)
        assert width == (2 if count <= NARROW_CAPACITY else 4)
        assert verify(data, 17) and verify(data, 17, affine)
        if count == 65537:
            malformed = HEADER.pack(2, count, 1) + data[HEADER.size:-12] + ROWS[2].pack(0, 0, 0)
            assert not verify(malformed, 17)
    for width, row_format in ROWS.items():
        data = encode([None, point], [(0, 1, 1)], width)
        for end in range(len(data)):
            assert not verify(data[:end], 17)
        assert not verify(b"\x03" + data[1:], 17)
        assert not verify(data + b"\x00", 17)
        assert not verify(data[:-row_format.size] + row_format.pack(0, 2, 1), 17)
        wrong_infinity = HEADER.size + 4
        assert not verify(data[:wrong_infinity] + b"\0"*4 + data[wrong_infinity+4:], 17)
    print(f"{checks} exhaustive encoding/certificate cases and malformed input controls")


def sample_shared(p, seed):
    rng = random.Random(p + seed)
    while True:
        x = rng.randrange(p)
        rhs = (x**3 + 2*x + 3) % p
        y = pow(rhs, (p+1)//4, p)
        if y*y % p != rhs:
            continue
        point = (x, y)
        points = [None]
        for _ in range(512):
            multiple = ec_add(points[-1], point, 2, p)
            if multiple is None:
                break
            points.append(multiple)
        if len(points) == 513:
            break
    rows = []
    for code in rng.sample(range(256**2), 8192):
        left, right = divmod(code, 256)
        rows.append((left+1, right+1, left+right+2))
    return points, rows


def measure(p, seed):
    points, rows = sample_shared(p, seed)
    data = [encode(points, rows, width) for width in ROWS]
    for certificate in data:
        assert verify(certificate, p, affine) and verify(certificate, p)
    invalid = [encode(points, rows[:-1] + [(0, 1, 2)], width) for width in ROWS]
    for certificate in invalid:
        assert not verify(certificate, p, affine) and not verify(certificate, p)

    samples = [[], []]
    for repeat in range(15):
        for i in (repeat % 2, 1 - repeat % 2):
            start = time.perf_counter_ns()
            accepted = verify(data[i], p)
            elapsed = time.perf_counter_ns() - start
            assert accepted
            samples[i].append(elapsed)
    peak_bytes = []
    for certificate in data:
        tracemalloc.start()
        try:
            assert verify(certificate, p)
            peak_bytes.append(tracemalloc.get_traced_memory()[1])
        finally:
            tracemalloc.stop()
    narrow, wide = (statistics.median(times) for times in samples)
    print(f"{p.bit_length():2} {seed} {len(data[0])} {len(data[1])} "
          f"{1-len(data[0])/len(data[1]):.4f} {narrow/1e6:.3f} {wide/1e6:.3f} "
          f"{wide/narrow:.3f} {peak_bytes[0]} {peak_bytes[1]}")


if __name__ == "__main__":
    certify()
    print("bits seed narrow_bytes wide_bytes fraction_saved narrow_ms wide_ms speedup narrow_peak wide_peak")
    for field_prime in PRIMES:
        for fixture_seed in (133, 134, 135):
            measure(field_prime, fixture_seed)
