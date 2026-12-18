"""Replay native packed and decoded synthetic certificates, including Python setup."""

import argparse
import ctypes
from dataclasses import dataclass
from functools import partial
from hashlib import sha256
from itertools import islice, product
from math import isqrt
from pathlib import Path
from random import Random
import runpy
from statistics import median
import struct
import subprocess
import tempfile
from time import perf_counter_ns
import tracemalloc

HERE = Path(__file__).resolve().parent
ARITH = runpy.run_path(str(HERE / "relation-verification.py"))
affine, chord = ARITH["affine_check"], ARITH["collinear_check"]
ec_add, ec_points, on_curve = ARITH["ec_add"], ARITH["ec_points"], ARITH["on_curve"]
A, B = 2, 3
ROW = struct.Struct("<III")
HEADER = struct.Struct("<32sI")


@dataclass(frozen=True)
class Layout:
    point: struct.Struct
    parameters: struct.Struct
    infinity: tuple[int, int]
    native_prime: type
    primes: tuple[int, ...]


NARROW = Layout(
    struct.Struct("<II"), struct.Struct("<III"), (0xffffffff,) * 2,
    ctypes.c_uint32, (1019, 65519, 16777199, 2147483647),
)
WIDE = Layout(
    struct.Struct("<QQ"), struct.Struct("<QII"), (0xffffffffffffffff,) * 2,
    ctypes.c_uint64, (2305843009213693951, 4611686018427387847, 9223372036854775783),
)


def fingerprint(table, p, layout):
    digest = sha256(layout.parameters.pack(p, A, B))
    digest.update(table)
    return digest.digest()


def encode(points, layout):
    return b"".join(layout.point.pack(*(layout.infinity if q is None else q)) for q in points)


def certificate(identity, rows):
    return HEADER.pack(identity, len(rows)) + b"".join(ROW.pack(*row) for row in rows)


def python_replay(table, data, certificates, p, check=chord, *, layout, staged=False):
    if not table or len(table) % layout.point.size or not certificates:
        return False
    points = []
    for pair in layout.point.iter_unpack(table):
        q = None if pair == layout.infinity else pair
        if not on_curve(q, A, B, p):
            return False
        if not staged:
            points.append(q)
    identity = fingerprint(table, p, layout)
    if staged:
        points = tuple(None if pair == layout.infinity else pair for pair in layout.point.iter_unpack(table))
    view = memoryview(data)
    start = 0
    for _ in range(certificates):
        if len(data) - start < HEADER.size:
            return False
        supplied, n = HEADER.unpack_from(data, start)
        start += HEADER.size
        stop = start + ROW.size * n
        if supplied != identity or not n or stop > len(data):
            return False
        for i, j, k in ROW.iter_unpack(view[start:stop]):
            if i >= len(points) or j >= len(points) or k >= len(points):
                return False
            if not check(points[i], points[j], points[k], A, p):
                return False
        start = stop
    return start == len(data)


def native_wrapper(kernel, layout):
    def verify(table, data, certificates, p):
        if type(table) is not bytes or type(data) is not bytes or not 0 <= certificates <= 0xffffffff:
            return False
        if not 3 < p < layout.infinity[0] // 2 + 1 or not p & 1:
            return False
        return kernel(table, len(table), data, len(data), certificates, fingerprint(table, p, layout), p)
    return verify


def native_stream_wrapper(kernel, layout):
    kernel.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_int, ctypes.c_uint32,
                       ctypes.c_char_p, layout.native_prime, ctypes.c_size_t]
    kernel.restype = ctypes.c_bool

    def verify(table, fd, certificates, p, chunk_cap=0):
        if type(table) is not bytes or not 0 < certificates <= 0xffffffff:
            return False
        if not 3 < p < layout.infinity[0] // 2 + 1 or not p & 1:
            return False
        return kernel(table, len(table), fd, certificates, fingerprint(table, p, layout),
                      p, chunk_cap)

    return verify


def compile_checks(directory, sanitize, layout, *, reciprocal=False, membership=False,
                   exceptional_reciprocal=False, tangent_cache=False, row_policy=None,
                   stream=False, read_ahead=False):
    suffix = "-reciprocal" if reciprocal else ""
    if membership:
        suffix = "-membership"
    if exceptional_reciprocal:
        suffix = "-exceptional"
    if tangent_cache:
        suffix = "-tangent-cache"
    if row_policy:
        suffix = f"-row-cache-{row_policy}"
    if stream:
        suffix += "-stream"
    if read_ahead:
        suffix += "-read-ahead"
    target = Path(directory) / f"verify{suffix}.so"
    flags = ["-O3", "-std=c11", "-Wall", "-Wextra", "-Werror", "-shared", "-fPIC"]
    if layout is WIDE:
        flags.append('-DWIDE_FIELDS')
    if reciprocal:
        flags.extend(("-DWIDE_RECIPROCAL", "-DWIDE_RECIPROCAL_TEST"))
    if membership:
        flags.extend(("-DWIDE_MEMBERSHIP", "-DWIDE_MEMBERSHIP_TEST"))
    if exceptional_reciprocal:
        flags.append("-DWIDE_EXCEPTIONAL")
    if tangent_cache:
        flags.append("-DWIDE_TANGENT_CACHE")
    if row_policy:
        flags.append("-DWIDE_ROW_CACHE")
    if row_policy == "adaptive":
        flags.append("-DWIDE_ADAPTIVE_ROW_CACHE")
    elif row_policy in ("record", "scan", "segment"):
        flags.append("-DWIDE_RECORD_ROW_CACHE")
    if row_policy in ("scan", "segment"):
        flags.append("-DWIDE_SCAN_PERIOD")
    if row_policy == "segment":
        flags.append("-DWIDE_SEGMENT_REUSE")
    if stream:
        flags.append("-DWIDE_STREAM_REPLAY")
    if read_ahead:
        flags.append("-DWIDE_STREAM_READ_AHEAD")
    if sanitize:
        flags += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
    source = str(HERE / "native-packed-batches.c")
    objects = []
    if row_policy in ("scan", "segment"):
        # Build the fallback separately so a failed scan runs the matched
        # fixed-stride code without changing how the compiler emits its loop.
        control = Path(directory) / "fixed-control.o"
        excluded = {"-shared", "-DWIDE_SCAN_PERIOD", "-DWIDE_SEGMENT_REUSE",
                    "-DWIDE_STREAM_REPLAY", "-DWIDE_STREAM_READ_AHEAD",
                    "-DWIDE_RECIPROCAL_TEST", "-DWIDE_MEMBERSHIP_TEST"}
        control_flags = [flag for flag in flags if flag not in excluded]
        subprocess.run(["cc", *control_flags, "-Dverify_packed=verify_fixed_packed",
                        "-Dverify_decoded=verify_fixed_decoded", "-c", source, "-o", str(control)], check=True)
        objects.append(str(control))
    if read_ahead:
        # Isolate the new reader so its retry leaves other readers' compiled loops intact.
        excluded = {"-shared", "-DWIDE_RECIPROCAL_TEST", "-DWIDE_MEMBERSHIP_TEST"}
        window_flags = [flag for flag in flags if flag not in excluded]
        window_flags.append("-DWIDE_IN_WINDOW_PERIOD")
        full_window = ("-DWIDE_PERSISTENT_WINDOW_PERIOD", "-DWIDE_DUAL_WINDOW_PERIOD",
                       "-DWIDE_FULL_WINDOW_PERIOD")
        continuation = (*full_window, "-DWIDE_FULL_WINDOW_CONTINUATION")
        late_continuation = "-Dreplay_full_continuation=replay_late_full_continuation"
        refresh_continuation = "-Dreplay_full_continuation=replay_refresh_full_continuation"
        refresh = (*continuation, "-DWIDE_LATE_WINDOW_CONTINUATION", "-DWIDE_REFRESH_WINDOW_CONTINUATION")
        half_continuation = "-Dreplay_full_continuation=replay_half_full_continuation"
        packed_continuation = "-Dreplay_full_continuation=replay_packed_full_continuation"
        repartitioned_continuation = "-Dreplay_full_continuation=replay_repartitioned_full_continuation"
        packed = (*refresh, "-DWIDE_HALF_WINDOW_CONTINUATION", "-DWIDE_PACKED_WINDOW_CONTINUATION")
        for name, variant in (("in-window-period", ()),
                              ("dual-window-period", ("-DWIDE_DUAL_WINDOW_PERIOD",)),
                              ("persistent-window-period", ("-DWIDE_PERSISTENT_WINDOW_PERIOD",
                                                            "-DWIDE_CAPPED_WINDOW_ENTRY")),
                              ("full-window-period", full_window),
                              ("full-window-continuation", continuation),
                              ("late-window-period", (*full_window, late_continuation,
                                                      "-Dverify_full_window_period_reuse="
                                                      "verify_late_window_period_reuse")),
                              ("late-window-continuation", (*continuation, late_continuation,
                                                            "-DWIDE_LATE_WINDOW_CONTINUATION")),
                              ("refresh-window-period", (*full_window, refresh_continuation,
                                                         "-Dverify_full_window_period_reuse="
                                                         "verify_refresh_window_period_reuse")),
                              ("refresh-window-continuation", (*refresh, refresh_continuation)),
                              ("shared-window-entry", (*full_window, half_continuation,
                                                       "-DWIDE_PACKED_WINDOW_ENTRY",
                                                       "-Dverify_full_window_period_reuse="
                                                       "verify_half_window_period_reuse")),
                              ("half-window-continuation", (*refresh, half_continuation,
                                                            "-DWIDE_HALF_WINDOW_CONTINUATION")),
                              ("packed-window-continuation", (*packed, packed_continuation)),
                              ("repartitioned-window-continuation",
                               (*packed, repartitioned_continuation, "-DWIDE_REPARTITION_WINDOW_CONTINUATION"))):
            window = Path(directory) / f"{name}.o"
            subprocess.run(["cc", *window_flags, *variant, "-c", source, "-o", str(window)], check=True)
            objects.append(str(window))
    subprocess.run(["cc", *flags, source, *objects, "-o", str(target)], check=True)
    lib = ctypes.CDLL(str(target))
    if membership:
        certify_membership(lib.test_wide_membership)
    elif reciprocal:
        certify_divisibility(lib.test_wide_divisibility)
    checks = []
    for name in ("verify_packed", "verify_decoded"):
        kernel = getattr(lib, name)
        kernel.argtypes = [ctypes.c_char_p, ctypes.c_size_t, ctypes.c_char_p, ctypes.c_size_t,
                           ctypes.c_uint32, ctypes.c_char_p, layout.native_prime]
        kernel.restype = ctypes.c_bool
        checks.append(native_wrapper(kernel, layout))
    if stream:
        checks.append(native_stream_wrapper(lib.verify_stream, layout))
    if read_ahead:
        checks.append(native_stream_wrapper(lib.verify_read_ahead, layout))
        checks.append(native_stream_wrapper(lib.verify_window_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_rotated_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_sparse_rotated_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_prefix_rotated_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_two_change_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_three_pair_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_late_reference_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_seed_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_agreeing_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_adaptive_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_in_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_dual_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_persistent_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_full_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_late_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_refresh_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_half_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_packed_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_repartitioned_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_capped_long_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_bootstrapped_long_window_period_reuse, layout))
        checks.append(native_stream_wrapper(lib.verify_full_bootstrap_period_reuse, layout))
    return checks


def certify_divisibility(check):
    check.argtypes = [ctypes.c_uint64, ctypes.c_uint64, ctypes.c_bool, ctypes.c_uint64]
    check.restype = ctypes.c_bool
    top = 2**127 - 1
    mask = 2**64 - 1
    cases = 0
    for p in (7, *WIDE.primes):
        rng = Random(p)
        last_multiple = top // p
        values = {0, 1, top, top - 1, p - 1, p, p + 1}
        values.update(rng.randrange(top + 1) for _ in range(4096))
        quotients = (rng.randrange(last_multiple + 1) for _ in range(4096))
        for q in (0, 1, last_multiple - 1, last_multiple, *quotients):
            values.update(n for n in (q*p - 1, q*p, q*p + 1) if 0 <= n <= top)
        for magnitude in sorted(values):
            for negative in (False, True):
                n = -magnitude if negative else magnitude
                assert check(magnitude >> 64, magnitude & mask, negative, p) == (n % p == 0)
                cases += 1
        assert not check(2**63, 0, False, p)
        assert not check(2**63, 0, True, p)
    print(f"{cases} signed reciprocal values agree with exact remainder")


def compare(methods, table, data, count, p, accepted, layout):
    assert python_replay(table, data, count, p, affine, layout=layout) == accepted
    for method in methods:
        assert method(table, data, count, p) == accepted


def certify(methods, layout):
    total = 0
    for p in (7, 13, 17, 19, 23):
        points = [None, *ec_points(A, B, p)]
        table = encode(points, layout)
        ident = fingerprint(table, p, layout)
        for row in product(range(len(points)), repeat=3):
            expected = affine(*(points[i] for i in row), A, p)
            compare(methods, table, certificate(ident, [row]), 1, p, expected, layout)
            total += 1

    p = 17
    table = encode([None, ec_points(A, B, p)[0]], layout)
    ident = fingerprint(table, p, layout)
    good = certificate(ident, [(0, 1, 1)]) * 2
    compare(methods, table, good, 2, p, True, layout)
    for end in range(len(good)):
        compare(methods, table, good[:end], 2, p, False, layout)
    for count in (0, 1, 3):
        compare(methods, table, good, count, p, False, layout)
    for bad in (good + b"x", bytes(32) + good[32:], good[:32] + b"\xff"*4 + good[36:],
                good[:32] + bytes(4) + good[36:],
                good[:-ROW.size] + ROW.pack(0, 1, 2),
                good[:-ROW.size] + ROW.pack(0, 1, 0)):
        compare(methods, table, bad, 2, p, False, layout)
    for bad in (table[:-1], table + layout.point.pack(layout.infinity[0], 0),
                table + layout.point.pack(0, 0), table + layout.point.pack(p, 0)):
        # Rebind each malformed table to its own identifier. Membership must reject it.
        ident = fingerprint(bad, p, layout)
        compare(methods, bad, certificate(ident, [(0, 1, 1)]) * 2, 2, p, False, layout)
    valid_table = table + layout.point.pack(*layout.infinity)
    compare(methods, valid_table, good, 2, p, False, layout)
    assert not methods[0](table, good, -1, p)
    assert not methods[0](table, good, 2**32 + 2, p)
    assert not methods[0](bytearray(table), good, 2, p)
    for slots in (768, 769):
        large = layout.point.pack(*layout.infinity) * slots
        replay = certificate(fingerprint(large, p, layout), [(0, slots - 1, 0)])
        assert methods[0](large, replay, 1, p)
        assert methods[1](large, replay, 1, p) == (slots == 768)
    print(f"{total} exhaustive triples and malformed batch controls agree")


def point_at(p, x, *, upper=False):
    rhs = (x**3 + A*x + B) % p
    root = pow(rhs, (p + 1) // 4, p)
    if root * root % p != rhs:
        return None
    return (x, max(root, (-root) % p) if upper else root)


def certify_membership(check):
    check.argtypes = [ctypes.c_uint64, ctypes.c_uint64, ctypes.c_uint64]
    check.restype = ctypes.c_bool
    cases = 0
    for p in WIDE.primes:
        rng = Random(p)
        limit = WIDE.infinity[0]
        edges = (0, 1, p - 2, p - 1, p, 2**63, limit)
        candidates = list(product(edges, repeat=2))
        candidates.extend((rng.randrange(p), rng.randrange(p)) for _ in range(4096))
        for x in range(p - 128, p):
            q = point_at(p, x)
            if q:
                candidates.extend((q, (x, (-q[1]) % p)))
        # These invalid canonical points exercise opposite signs at wide magnitudes.
        x = p - isqrt(p - 1)
        candidates.extend(((0, p - 1), (x, 0)))
        if p.bit_length() == 63:
            assert (p - 1)**2 - B > 2**125
            assert -((x*x % p + A) * x + B) < -(2**125)
        for x, y in candidates:
            point = None if (x, y) == WIDE.infinity else (x, y)
            assert check(x, y, p) == on_curve(point, A, B, p)
            cases += 1
    print(f"{cases} wide point membership decisions agree with the Python oracle")


def certified_fixture_prime(p):
    """Deterministic Miller–Rabin witness set for integers below 2**64."""
    assert p % 4 == 3 and 3 < p < 2**63
    odd_part = (p - 1) // 2
    for witness in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if witness % p and pow(witness, odd_part, p) not in (1, p - 1):
            return False
    return True


def certify_wide_boundary(methods, p):
    assert certified_fixture_prime(p)
    high = next(q for x in range(p - 1, p - 512, -1) if (q := point_at(p, x)) and q[1])
    upper_points = (point_at(p, x, upper=True) for x in range(512))
    low1, low2 = islice((pt for pt in upper_points if pt and 4 * pt[1] >= 3 * p), 2)
    doubled = ec_add(high, high, A, p)
    ordinary = ec_add(low1, high, A, p)
    assert doubled is not None and doubled[0] != high[0]
    negative_double = (doubled[0], (-doubled[1]) % p)
    points = [None, high, doubled, (high[0], (-high[1]) % p), low1, low2, ordinary,
              negative_double, (p - 1, 0)]
    table = encode(points, WIDE)
    identity = fingerprint(table, p, WIDE)
    compare(methods, table, certificate(identity, [(1, 1, 2), (1, 3, 0), (4, 1, 6),
                                                   (1, 7, 3), (8, 8, 0), (0, 8, 8)]),
            1, p, True, WIDE)
    x1, y1 = low1
    x2, y2 = high
    x3, y3 = low2
    determinant = (y2 - y1) * (x3 - x1) + (y3 + y1) * (x2 - x1)
    derivative = 3 * high[0] ** 2 + A
    if p.bit_length() == 63:
        assert determinant > 2**126 and derivative > 2**127 - 1
    for row in ((4, 1, 5), (1, 4, 5), (1, 1, 3), (1, 7, 1), (8, 8, 8)):
        compare(methods, table, certificate(identity, [row]), 1, p, False, WIDE)
    for coords in ((p, 0), (0, p), (2**63, 0), (WIDE.infinity[0], p - 1)):
        invalid = table + WIDE.point.pack(*coords)
        record = certificate(fingerprint(invalid, p, WIDE), [(0, 1, 1)])
        compare(methods, invalid, record, 1, p, False, WIDE)
    # Slots 1 and 257 map to the same cache slot and must retain distinct tags.
    double_low = ec_add(low1, low1, A, p)
    collision = points + [None] * (257 - len(points)) + [low1, double_low, double_low]
    collision_table = encode(collision, WIDE)
    collision_identity = fingerprint(collision_table, p, WIDE)
    rows = [(1, 1, 2)] * 2 + [(257, 257, 258)] * 2 + [(1, 1, 2),
            (257, 257, 259), (257, 257, 258), (257, 257, 258)]
    compare(methods, collision_table, certificate(collision_identity, rows), 1, p, True, WIDE)
    compare(methods, collision_table, certificate(collision_identity, rows + [(257, 257, 2)]),
            1, p, False, WIDE)
    print(f"{p.bit_length()}-bit boundary controls passed, determinant uses "
          f"{determinant.bit_length()} bits and tangent numerator uses {derivative.bit_length()}")


def fixture(p, seed, layout, *, exceptional=False, doubling_only=False):
    rng = Random(p + seed)
    while True:
        x = rng.randrange(p)
        point = point_at(p, x)
        if point is None:
            continue
        points = [None]
        for _ in range(512):
            multiple = ec_add(points[-1], point, A, p)
            if multiple is None:
                break
            points.append(multiple)
        if len(points) == 513:
            break
    table = encode(points, layout)
    ident = fingerprint(table, p, layout)
    batch = []
    for _ in range(16):
        pairs = (divmod(code, 256) for code in rng.sample(range(256**2), 512))
        if doubling_only:
            rows = [(i + 1, i + 1, 2 * (i + 1)) for i, _ in pairs]
        elif exceptional:
            rows = [(0, i + 1, i + 1) if j % 2 else (i + 1, i + 1, 2 * (i + 1))
                    for i, j in pairs]
        else:
            rows = [(i + 1, j + 1, i + j + 2) for i, j in pairs]
        batch.append(certificate(ident, rows))
    return table, b"".join(batch)


def low_reuse_fixture(p, seed, layout, *, doubling_only=False):
    rng = Random(p + seed)

    def sample_point():
        while True:
            q = point_at(p, rng.randrange(p))
            if q is not None:
                return q

    points, certificates = [], []
    for _ in range(16):
        rows = []
        for _ in range(512):
            left = sample_point()
            right = left if doubling_only else sample_point()
            total = ec_add(left, right, A, p)
            index = len(points)
            if doubling_only:
                points.extend((left, total))
                rows.append((index, index, index + 1))
            else:
                points.extend((left, right, total))
                rows.append((index, index + 1, index + 2))
        certificates.append(rows)
    table = encode(points, layout)
    ident = fingerprint(table, p, layout)
    return table, b"".join(certificate(ident, rows) for rows in certificates)


def measure(methods, table, batch, p):
    samples = [[] for _ in methods]
    repetitions = 8
    for i in range(15):
        for offset in range(len(methods)):
            index = (offset + i) % len(methods)
            method = methods[index]
            start = perf_counter_ns()
            for _ in range(repetitions):
                assert method(table, batch, 16, p)
            samples[index].append((perf_counter_ns() - start) / repetitions)
    peaks = []
    for method in methods:
        tracemalloc.start()
        try:
            assert method(table, batch, 16, p)
            peaks.append(tracemalloc.get_traced_memory()[1])
        finally:
            tracemalloc.stop()
    return [median(values) / 1000 for values in samples], peaks


def run(methods, checks_only, layout, *, exceptional=False):
    certify(methods, layout)
    python_decoded = partial(python_replay, layout=layout)
    python_staged = partial(python_replay, layout=layout, staged=True)
    if layout is WIDE:
        for p in layout.primes:
            certify_wide_boundary(methods, p)
    names = ["python_decoded", "python_staged", "native_packed", "native_decoded"]
    if len(methods) == 3:
        names.append("native_reciprocal")
    print("bits seed", *(name + "_us" for name in names), *(name + "_peak" for name in names))
    for p in layout.primes:
        for seed in (133, 134, 135):
            table, batch = fixture(p, seed, layout, exceptional=exceptional)
            compare((*methods, python_staged), table, batch, 16, p, True, layout)
            compare(methods, table, batch[:-ROW.size] + ROW.pack(0, 1, 2), 16, p, False, layout)
            if not checks_only:
                times, peaks = measure((python_decoded, python_staged, *methods), table, batch, p)
                print(p.bit_length(), seed, *(f"{t:.3f}" for t in times), *peaks)


def run_membership(controls, checked, checks_only):
    methods = (*controls, *checked)
    certify(methods, WIDE)
    print("workload bits seed slots remainder_us membership_us remainder_peak membership_peak")
    for p in WIDE.primes:
        certify_wide_boundary(methods, p)
        for seed in (133, 134, 135):
            for workload, build in (("shared", fixture), ("low-reuse", low_reuse_fixture)):
                table, batch = build(p, seed, WIDE)
                count = len(table) // WIDE.point.size
                compare(checked, table, batch, 16, p, True, WIDE)
                invalid = batch[:-ROW.size] + ROW.pack(0, 1, count)
                compare(checked, table, invalid, 16, p, False, WIDE)
                if not checks_only:
                    times, peaks = measure(checked, table, batch, p)
                    print(workload, p.bit_length(), seed, count, *(f"{t:.3f}" for t in times), *peaks)


def run_exceptional(controls, checked, checks_only):
    methods = (*controls, *checked)
    certify(methods, WIDE)
    print("workload bits seed baseline_us reciprocal_us cached_us baseline_peak reciprocal_peak cached_peak")
    workloads = (("ordinary", fixture), ("doubling", partial(fixture, doubling_only=True)),
                 ("doubling-low-reuse", partial(low_reuse_fixture, doubling_only=True)))
    for p in WIDE.primes:
        certify_wide_boundary(methods, p)
        for seed in (133, 134, 135):
            for label, build in workloads:
                table, batch = build(p, seed, WIDE)
                compare(checked, table, batch, 16, p, True, WIDE)
                invalid = batch[:-ROW.size] + ROW.pack(0, 1, len(table) // WIDE.point.size)
                compare(checked, table, invalid, 16, p, False, WIDE)
                if not checks_only:
                    times, peaks = measure(checked, table, batch, p)
                    print(label, p.bit_length(), seed, *(f"{t:.3f}" for t in times), *peaks)


def ordinary_rows(table):
    xs = tuple(x for x, _ in WIDE.point.iter_unpack(table))
    for left in range(1, 257):
        for right in range(1, 257):
            result = left + right
            if len({xs[left], xs[right], xs[result]}) == 3:
                yield left, right, result


def row_slot(row):
    left, right, result = row
    return ((left * 0x9e3779b1 ^ right * 0x85ebca77 ^ result * 0xc2b2ae3d) & 0xffffffff) >> 24


def certify_row_cache(methods, p):
    table, _ = fixture(p, 133, WIDE)
    rows = list(ordinary_rows(table))
    count = len(table) // WIDE.point.size
    for left, right, result in rows[:128]:
        target = row_slot((left, right, result))
        alias = next((s for s in range(1, count) if s != result and row_slot((left, right, s)) == target),
                     None)
        if alias is not None:
            break
    assert alias is not None
    row = (left, right, result)
    invalid = (left, right, alias)
    collision = next(q for q in rows if q != row and row_slot(q) == target)
    ident = fingerprint(table, p, WIDE)
    prefix = [row] * 256
    compare(methods, table, certificate(ident, prefix + [collision, row, collision]), 1, p, True, WIDE)
    compare(methods, table, certificate(ident, prefix + [invalid]), 1, p, False, WIDE)
    # A malformed row repeated in the preflight must never seed a verified result.
    compare(methods, table, certificate(ident, [invalid] * 256), 1, p, False, WIDE)
    # Repeat a valid tuple before presenting a different table identity.
    batch = certificate(ident, prefix) + certificate(bytes(32), [row])
    compare(methods, table, batch, 2, p, False, WIDE)


def run_row_cache(controls, checked, checks_only):
    methods = (*controls, *checked)
    certify(methods, WIDE)
    print("workload bits seed baseline_us forced_us adaptive_us baseline_peak forced_peak adaptive_peak")
    for p in WIDE.primes:
        certify_wide_boundary(methods, p)
        certify_row_cache(checked, p)
        for seed in (133, 134, 135):
            table, _ = fixture(p, seed, WIDE)
            rows = list(ordinary_rows(table))
            identity = fingerprint(table, p, WIDE)
            for workset in (32, 128, 512, 8192):
                cycle = Random(p + seed).sample(rows, workset)
                batch_rows = cycle * (8192 // workset)
                batch = b"".join(certificate(identity, batch_rows[i:i + 512])
                                 for i in range(0, 8192, 512))
                compare(checked, table, batch, 16, p, True, WIDE)
                if not checks_only:
                    times, peaks = measure(checked, table, batch, p)
                    print(workset, p.bit_length(), seed, *(f"{t:.3f}" for t in times), *peaks)


def record_batch(table, seed, p, workload):
    rows = list(ordinary_rows(table))
    rng = Random(p + seed)
    unique = rng.sample(rows, 8192)
    workset = {"cycle97": 97, "late97": 97, "cycle173": 173, "cycle255": 255,
               "cycle256": 256, "cycle257": 257, "cycle262": 262, "cycle263": 263}.get(workload, 128)
    cycle = rng.sample(rows, workset)
    records = []
    for record in range(16):
        start = 512 * record
        if (workload.startswith("cycle") or
                (workload == "late" and record >= 4) or
                (workload == "late97" and record >= 8) or
                (workload == "churn" and record % 2 == 1)):
            if workload == "churn":
                cycle = rng.sample(rows, 128)
            chosen = (cycle * ((512 + len(cycle) - 1) // len(cycle)))[:512]
        else:
            chosen = unique[start:start + 512]
        records.append(chosen)
    return records


def run_record_cache(controls, checked, checks_only, *, scan_period=False):
    certify((*controls, *checked), WIDE)
    middle, last = ("fixed_stride", "bounded_scan") if scan_period else ("first_probe", "per_record")
    print(f"workload bits seed baseline_us {middle}_us {last}_us baseline_peak {middle}_peak {last}_peak")
    workloads = ("cycle128", "late", "churn", "unique", "cycle97")
    if scan_period:
        workloads = ("cycle97", "late97", "cycle173", "cycle257", "unique", "cycle128")
    for p in WIDE.primes:
        certify_wide_boundary(checked, p)
        certify_row_cache(checked, p)
        for seed in (133, 134, 135):
            table, _ = fixture(p, seed, WIDE)
            ident = fingerprint(table, p, WIDE)
            for workload in workloads:
                records = record_batch(table, seed, p, workload)
                encoded = [certificate(ident, rows) for rows in records]
                batch = b"".join(encoded)
                compare(checked, table, batch, 16, p, True, WIDE)
                if workload in ("late", "late97") or (scan_period and workload == "cycle97"):
                    prefix = b"".join(encoded[:-1])
                    compare(checked, table, batch[:-1], 16, p, False, WIDE)
                    partial_record = certificate(ident, records[-1][:-7])
                    compare(checked, table, prefix + partial_record, 16, p, True, WIDE)
                    oversized = HEADER.pack(ident, 0xffffffff) + encoded[-1][HEADER.size:]
                    compare(checked, table, prefix + oversized, 16, p, False, WIDE)
                    left, right, result = records[-1][-1]
                    wrong = ROW.pack(left, right, 1 if result != 1 else 2)
                    compare(checked, table, batch[:-ROW.size] + wrong, 16, p, False, WIDE)
                if scan_period and workload == "unique" and seed == 133:
                    # All candidate left indices yield the same anchor byte.
                    # The scan must fall back cleanly even when its cap is reached.
                    saturated = [(1, i, i + 1) for i in range(2, 257)]
                    compare(checked, table, certificate(ident, saturated), 1, p, True, WIDE)
                    bad = saturated[:-1] + [(1, 256, 256)]
                    compare(checked, table, certificate(ident, bad), 1, p, False, WIDE)
                    for length in (1, 7, 11, 12, 100, 101, 102):
                        partial = certificate(ident, records[0][:length])
                        compare(checked, table, partial, 1, p, True, WIDE)
                    short = certificate(ident, records[0][:1])
                    compare(checked, table, short * 129, 129, p, True, WIDE)
                    compare(checked, table, short * 129, 0xffffffff, p, False, WIDE)
                if scan_period and workload == "late97" and seed == 133:
                    # A plausible late period with an unrelated identifier can
                    # be observed by discovery without authenticating its rows.
                    late = list(encoded)
                    late[8] = bytes(32) + late[8][32:]
                    compare(checked, table, b"".join(late), 16, p, False, WIDE)
                if not checks_only:
                    times, peaks = measure(checked, table, batch, p)
                    print(workload, p.bit_length(), seed, *(f"{t:.3f}" for t in times), *peaks)


def segment_records(table, p, seed, period, *, dense=False):
    rows = Random(seed + p).sample(list(ordinary_rows(table)), 8192 + period)
    cycle = rows[:period]
    replacements = iter(rows[period:])
    records = []
    for _ in range(16):
        record = list(cycle)
        while len(record) < 512:
            count = min(period, 512 - len(record))
            block = cycle[:count]
            if dense:
                block[4:] = [next(replacements) for _ in block[4:]]
            else:
                block[-1] = next(replacements)
            record.extend(block)
        records.append(record)
    return records


def run_segment_reuse(controls, checked, checks_only):
    certify((*controls, *checked), WIDE)
    print("workload bits seed uncached_us whole_block_us segmented_us uncached_peak whole_block_peak segmented_peak")
    for p in WIDE.primes:
        certify_wide_boundary(checked, p)
        certify_row_cache(checked, p)
        for seed in (133, 134, 135):
            table, _ = fixture(p, seed, WIDE)
            identity = fingerprint(table, p, WIDE)
            for period, dense in ((97, False), (128, False), (97, True), (None, False)):
                records = (segment_records(table, p, seed, period, dense=dense)
                           if period else record_batch(table, seed, p, "unique"))
                encoded = [certificate(identity, rows) for rows in records]
                batch = b"".join(encoded)
                compare(checked, table, batch, 16, p, True, WIDE)
                if period and not dense:
                    prefix = b"".join(encoded[:-1])
                    partial = certificate(identity, records[-1][:-7])
                    compare(checked, table, prefix + partial, 16, p, True, WIDE)
                    left, right, result = records[-1][-1]
                    wrong = ROW.pack(left, right, 1 if result != 1 else 2)
                    compare(checked, table, batch[:-ROW.size] + wrong, 16, p, False, WIDE)
                    compare(checked, table, batch[:-1], 16, p, False, WIDE)
                    # Inject a wrong result into a segment identical to its
                    # reference before the change, away from the existing mutation.
                    later = records[-1].copy()
                    left, right, result = later[period + 7]
                    later[period + 7] = left, right, 1 if result != 1 else 2
                    compare(checked, table, prefix + certificate(identity, later), 16, p, False, WIDE)
                elif dense:
                    # The final row follows multiple changed segments, so it
                    # exercises the full-suffix fallback after the second one.
                    left, right, result = records[-1][-1]
                    wrong = ROW.pack(left, right, 1 if result != 1 else 2)
                    compare(checked, table, batch[:-ROW.size] + wrong, 16, p, False, WIDE)
                if not checks_only:
                    times, peaks = measure(checked, table, batch, p)
                    label = f"{'dense' if dense else 'sparse'}{period}" if period else "unique"
                    print(label, p.bit_length(), seed, *(f"{t:.3f}" for t in times), *peaks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sanitize", action="store_true")
    parser.add_argument("--checks-only", action="store_true")
    parser.add_argument("--wide", action="store_true", help="compile a 64-bit coordinate layout")
    parser.add_argument("--reciprocal", action="store_true", help="compare wide reciprocal and remainder kernels")
    parser.add_argument("--exceptional", action="store_true", help="benchmark only identity and doubling rows")
    parser.add_argument("--membership", action="store_true", help="compare membership with reciprocal rows fixed")
    parser.add_argument("--exceptional-reciprocal", action="store_true", help="compare wide exceptional-row checks")
    parser.add_argument("--row-cache", action="store_true", help="study full-triple caching for ordinary rows")
    parser.add_argument("--record-adaptive", action="store_true", help="compare per-record and first-record cache selection")
    parser.add_argument("--scan-period", action="store_true", help="compare bounded period scanning with fixed strides")
    parser.add_argument("--segment-reuse", action="store_true", help="compare exact segments with whole-block fallback")
    args = parser.parse_args()
    layout = WIDE if args.wide else NARROW
    if args.reciprocal and layout is not WIDE:
        parser.error("--reciprocal requires --wide")
    if args.membership and (not args.reciprocal or args.exceptional):
        parser.error("--membership requires --wide --reciprocal and uses its own workloads")
    if args.exceptional_reciprocal and not args.membership:
        parser.error("--exceptional-reciprocal requires --wide --reciprocal --membership")
    if args.row_cache and not args.exceptional_reciprocal:
        parser.error("--row-cache requires --wide --reciprocal --membership --exceptional-reciprocal")
    if args.record_adaptive and not args.row_cache:
        parser.error("--record-adaptive requires --row-cache")
    if args.scan_period and not args.record_adaptive:
        parser.error("--scan-period requires --record-adaptive")
    if args.segment_reuse and not args.scan_period:
        parser.error("--segment-reuse requires --scan-period")
    with tempfile.TemporaryDirectory() as directory:
        methods = compile_checks(directory, args.sanitize, layout)
        if args.reciprocal:
            packed, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True)
        if args.membership:
            membership, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True, membership=True)
            if args.exceptional_reciprocal:
                exceptional, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True,
                                                membership=True, exceptional_reciprocal=True)
                cached, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True,
                                           membership=True, exceptional_reciprocal=True, tangent_cache=True)
                if args.row_cache:
                    forced, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True,
                                               membership=True, exceptional_reciprocal=True,
                                               tangent_cache=True, row_policy="forced")
                    adaptive, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True,
                                                 membership=True, exceptional_reciprocal=True,
                                                 tangent_cache=True, row_policy="adaptive")
                    if args.record_adaptive:
                        record, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True,
                                                   membership=True, exceptional_reciprocal=True,
                                                   tangent_cache=True, row_policy="record")
                        if args.scan_period:
                            scan, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True,
                                                     membership=True, exceptional_reciprocal=True,
                                                     tangent_cache=True, row_policy="scan")
                            if args.segment_reuse:
                                segmented, _ = compile_checks(directory, args.sanitize, layout, reciprocal=True,
                                                              membership=True, exceptional_reciprocal=True,
                                                              tangent_cache=True, row_policy="segment")
                                run_segment_reuse(methods, (cached, scan, segmented), args.checks_only)
                            else:
                                run_record_cache(methods, (cached, record, scan), args.checks_only, scan_period=True)
                        else:
                            run_record_cache(methods, (cached, adaptive, record), args.checks_only)
                    else:
                        run_row_cache(methods, (cached, forced, adaptive), args.checks_only)
                else:
                    run_exceptional(methods, (membership, exceptional, cached), args.checks_only)
            else:
                run_membership(methods, (packed, membership), args.checks_only)
        else:
            if args.reciprocal:
                methods.append(packed)
            run(methods, args.checks_only, layout, exceptional=args.exceptional)
