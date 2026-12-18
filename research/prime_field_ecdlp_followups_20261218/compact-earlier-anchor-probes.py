"""Reproduce the earlier-window UBSan checks and historical path comparisons."""

import argparse
from collections import Counter
from ctypes import CDLL, c_char_p, c_uint
from functools import cache
from itertools import product
from pathlib import Path
import runpy
from shutil import copyfile
from tempfile import TemporaryDirectory, TemporaryFile

HERE = Path(__file__).resolve().parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-earlier-anchor-checkpoint.py"))
TIMING = CHECKPOINT["TIMING"]
MODEL = runpy.run_path(str(HERE / "wide-certificate-streaming.py"))
LAYOUT = MODEL["WIDE"]
CAPS = (0, 37, 12378, 18558)
PREFIX = "compactthirdearly"

PROBE_STATE = """
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
#include <assert.h>
static uint64_t last_refill;
static unsigned counters[14];

void reset_probes(void) {
    last_refill = UINT64_MAX;
    memset(counters, 0, sizeof(counters));
}

unsigned read_probe(unsigned index) {
    return counters[index];
}

static void record_reuse(const retained_periods *retained, unsigned slot) {
    unsigned first = retained->slots[slot].period;
    unsigned second = retained->slots[slot ^ 1].period;
    if (first > MAX_RECORD_PERIOD && second > MAX_RECORD_PERIOD)
        ++counters[8 + slot];
}
#endif
"""

PROOF_WRAPPER = """
static inline bool prove_retained_period(
    const uint8_t *table, uint32_t points, const divisor *d, tangent_cache *cache,
    row_cache *verified, const uint8_t *body, uint32_t rows, stream_window *window,
    retained_periods *retained, unsigned period, uint32_t changed_tail) {
#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION
    assert(last_refill != window->refills);
    last_refill = window->refills;
    assert(sizeof(window->data) == 24720);
    size_t start = window->start, end = window->end;
    size_t seed_bytes = WINDOW_BYTES - retained->input_capacity;
    uint8_t unread[WINDOW_BYTES], seeds[WINDOW_BYTES], metadata[sizeof(*retained)];
    memcpy(unread, window->data + start, end - start);
    memcpy(seeds, window->data + retained->input_capacity, seed_bytes);
    memcpy(metadata, retained, sizeof(*retained));

    bool accepted = prove_retained_period_impl(table, points, d, cache, verified,
        body, rows, window, retained, period, changed_tail);
    assert(last_refill == window->refills);
    assert(end - start == window->end - window->start);
    assert(!memcmp(unread, window->data + window->start, end - start));
    ++counters[0];
    if (!accepted) {
        assert(start == window->start && end == window->end);
        assert(!memcmp(metadata, retained, sizeof(*retained)));
        assert(!memcmp(seeds, window->data + retained->input_capacity, seed_bytes));
        ++counters[1];
        return false;
    }
    counters[2] += period == 257;
    counters[3] += period == 263;
    counters[4] += period == 128;
    counters[5] += start != window->start &&
        spans_overlap(start, end - start, window->start, window->end - window->start);
    unsigned first = retained->slots[0].period;
    unsigned second = retained->slots[1].period;
    counters[6] += (first == 257 && second == 263) || (first == 263 && second == 257);
    counters[7] += first > MAX_RECORD_PERIOD && first == second;
    return true;
#else
    return prove_retained_period_impl(table, points, d, cache, verified,
        body, rows, window, retained, period, changed_tail);
#endif
}
"""

DIRECT_PROBE = """
unsigned selected_stride(const uint8_t *body, uint32_t rows, unsigned held) {
    uint32_t changed_tail = UINT32_MAX;
    return corroborate_long_period(body, rows, 128, held, &changed_tail);
}
"""


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"Cannot locate unique instrumentation site {old!r}")
    return text.replace(old, new)


def compile_probe(source, build):
    build.mkdir()
    for name in ("native-packed-batches.py", "relation-verification.py"):
        copyfile(source / name, build / name)
    code = (source / "native-packed-batches.c").read_text()
    marker = "    unsigned alternative = separating_pair_shift(reference, body, PERIOD, phase);"
    if marker in code:
        code = replace_once(code, marker, "    ++counters[12];\n" + marker)
    marker = "    unsigned alternative = separating_window_shift_263(reference, body, phase);"
    if marker in code:
        code = replace_once(code, marker, "    ++counters[12];\n" + marker)
        marker = "    return alternative < PERIOD && matches_retained_prefix_263(reference, body, alternative);"
        code = replace_once(code, marker, "    return alternative < PERIOD &&\n"
                            "           (++counters[13], matches_retained_prefix_263(reference, body, alternative));")
        marker = "static inline bool replay_reserved_compact("
        code = replace_once(code, marker,
                            "unsigned probe_retained_window_shift_263(\n"
                            "    const uint8_t *reference, const uint8_t *body, unsigned failed_phase) {\n"
                            "    return separating_window_shift_263(reference, body, failed_phase);\n"
                            "}\n\n" + marker)
    marker = "                replay_retained_prefix_263(base + candidate->reserve_offset, body, candidate->shift))\n                return true;"
    if marker in code:
        code = replace_once(code, marker,
                            "                (++counters[10], replay_retained_prefix_263(\n"
                            "                    base + candidate->reserve_offset, body, candidate->shift))) {\n"
                            "                ++counters[11];\n"
                            "                return true;\n"
                            "            }")
    marker = "} retained_periods;\n"
    code = replace_once(code, marker, marker + PROBE_STATE)
    marker = "static inline __attribute__((always_inline)) bool prove_retained_period("
    code = replace_once(code, marker, marker.replace("period(", "period_impl("))
    marker = ("#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION\n"
              "static __attribute__((cold, noinline)) unsigned corroborate_long_period(")
    code = replace_once(code, marker, PROOF_WRAPPER + marker)
    marker = "#endif\n\nstatic __attribute__((noinline)) bool refresh_retained_period("
    code = replace_once(code, marker, DIRECT_PROBE + marker)
    marker = ("    retained->recent = slot;\n    return true;\n}\n#endif\n\n"
              "static __attribute__((noinline)) bool replay_retained_period")
    code = replace_once(code, marker, "    record_reuse(retained, slot);\n" + marker)
    marker = "        candidate->shift = shift;\n        retained->recent = slot;\n        return true;"
    code = replace_once(code, marker, marker.replace("        return true;",
                        "#ifdef WIDE_REPARTITION_WINDOW_CONTINUATION\n"
                        "        record_reuse(retained, slot);\n#endif\n        return true;"))
    (build / "native-packed-batches.c").write_text(code)
    kernels = runpy.run_path(str(build / "native-packed-batches.py"))
    kernels["compile_checks"](build, True, kernels["WIDE"], reciprocal=True, membership=True,
                              exceptional_reciprocal=True, tangent_cache=True, row_policy="segment",
                              stream=True, read_ahead=True)
    library = CDLL(str(build / "verify-row-cache-segment-stream-read-ahead.so"))
    library.selected_stride.argtypes = c_char_p, c_uint, c_uint
    library.selected_stride.restype = c_uint
    library.read_probe.argtypes = (c_uint,)
    library.read_probe.restype = c_uint
    library.reset_probes.restype = None
    return library


def nomination(library, record, held):
    body = b"".join(MODEL["ROW"].pack(*row) for row in record)
    return library.selected_stride(body, len(record), held)


def reader(library):
    return MODEL["KERNELS"]["native_stream_wrapper"](library.verify_full_bootstrap_period_reuse,
                                                     LAYOUT)


def replace_stream(stream, payload):
    stream.seek(0)
    stream.truncate()
    stream.write(payload)
    stream.seek(0)


def verify_targets(baseline, candidate):
    names = tuple(name for name in TIMING["grid"](0, include_held_third=True,
                                                  include_earlier_window=True)
                  if name.startswith(PREFIX))
    streams = list(CHECKPOINT["CHECKPOINT"]["corpus"](MODEL, names))
    CHECKPOINT["verify_geometry"](MODEL, streams)
    counts = Counter()
    native = reader(candidate)
    with TemporaryFile(buffering=0) as stream:
        for prime, seed, table, _, name, records in streams:
            shape, placement = name.removeprefix(PREFIX).split("-")
            rows, held = int(shape[:3]), int(shape[3:])
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert nomination(baseline, record, held) == 128, name
                    assert nomination(candidate, record, held) == 263, name
                    counts["earlier nominations"] += 1
            for label, control in MODEL["compact_earlier_window_controls"](records[3]):
                assert all(nomination(lib, control, held) == 128
                           for lib in (baseline, candidate)), (name, label)
                counts["short controls"] += 1
            for family, expected in (("compactthirdtie", 520 - held), ("compactthirdheld", held)):
                previous = MODEL["periodic_records"](table, seed, prime,
                                                    f"{family}{rows + 4}{held}-{placement}")
                for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], previous, strict=True):
                    if short:
                        assert all(nomination(lib, record, held) == expected
                                   for lib in (baseline, candidate)), (name, family)
                        counts["complete later nominations"] += 1
                if family == "compactthirdtie":
                    for label, control in MODEL["compact_third_tie_controls"](previous[3], held):
                        expected = held if label == "held third anchor only" else 128
                        assert all(nomination(lib, control, held) == expected
                                   for lib in (baseline, candidate)), (name, label)
                        counts["later controls"] += 1
            for label, payload, expected in MODEL["compact_third_tie_cases"](
                    table, seed, prime, rows, held, placement, earlier_window=True):
                assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"],
                                       layout=LAYOUT) == expected, (name, label)
                for cap in CAPS:
                    replace_stream(stream, payload)
                    candidate.reset_probes()
                    assert native(table, stream.fileno(), 16, prime, cap) == expected, (name, label, cap)
                    counts["stream decisions"] += 1
                    if label == "target":
                        assert candidate.read_probe(8) and candidate.read_probe(9), (name, cap)
                        assert candidate.read_probe(7 if held == 263 else 6) == 1, (name, cap)
                        counts["both slots replayed"] += 1
                    if label in ("malformed record 3 row 112", "malformed record 3 row 271"):
                        assert candidate.read_probe(1), (name, cap, label)
                        counts["proof rejections"] += 1
    assert counts == {"earlier nominations": 1584, "short controls": 720,
                      "complete later nominations": 3168, "later controls": 864, "stream decisions": 8640,
                      "both slots replayed": 576, "proof rejections": 1152}, counts
    print(dict(counts), flush=True)


def verify_history(baseline, candidate, study=232, counter_count=7):
    libraries = baseline, candidate
    readers = tuple(map(reader, libraries))
    visits = Counter()
    with TemporaryFile(buffering=0) as stream:
        for prime, seed in product(LAYOUT.primes, TIMING["SEEDS"]):
            table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
            identity = MODEL["fingerprint"](table, prime, LAYOUT)

            @cache
            def encode(name):
                records = MODEL["periodic_records"](table, seed, prime, name)
                return b"".join(MODEL["certificate"](identity, record) for record in records)

            for cap in TIMING["CAPS"]:
                for name in TIMING["study_grid"](cap, study):
                    replace_stream(stream, encode(name))
                    snapshots = []
                    for lib, native in zip(libraries, readers, strict=True):
                        lib.reset_probes()
                        stream.seek(0)
                        assert native(table, stream.fileno(), 16, prime, cap), (name, cap)
                        snapshots.append(tuple(lib.read_probe(index) for index in range(counter_count)))
                    assert snapshots[0] == snapshots[1], (name, cap, prime, seed, snapshots)
                    visits[cap] += 1
    expected = {232: {0: 8181, 12378: 7524, 18558: 7524},
                233: {0: 8325, 12378: 7668, 18558: 7668},
                234: {0: 8685, 12378: 8028, 18558: 8028},
                235: {0: 8757, 12378: 8100, 18558: 8100},
                236: {0: 8973, 12378: 8316, 18558: 8316},
                237: {0: 9081, 12378: 8424, 18558: 8424},
                238: {0: 9117, 12378: 8460, 18558: 8460},
                239: {0: 9153, 12378: 8496, 18558: 8496},
                241: {0: 9189, 12378: 8532, 18558: 8532},
                242: {0: 9225, 12378: 8568, 18558: 8568},
                243: {0: 9261, 12378: 8604, 18558: 8604},
                244: {0: 9297, 12378: 8640, 18558: 8640},
                245: {0: 9333, 12378: 8676, 18558: 8676},
                246: {0: 9369, 12378: 8712, 18558: 8712},
                247: {0: 9405, 12378: 8748, 18558: 8748},
                248: {0: 9441, 12378: 8784, 18558: 8784},
                249: {0: 9477, 12378: 8820, 18558: 8820},
                250: {0: 9513, 12378: 8856, 18558: 8856},
                251: {0: 9549, 12378: 8892, 18558: 8892},
                252: {0: 9585, 12378: 8928, 18558: 8928},
                253: {0: 9621, 12378: 8964, 18558: 8964},
                254: {0: 9639, 12378: 8982, 18558: 8982},
                255: {0: 9648, 12378: 8991, 18558: 8991},
                256: {0: 9657, 12378: 9000, 18558: 9000},
                258: {0: 9666, 12378: 9009, 18558: 9009},
                259: {0: 9675, 12378: 9018, 18558: 9018},
                260: {0: 9684, 12378: 9027, 18558: 9027},
                261: {0: 9693, 12378: 9036, 18558: 9036},
                262: {0: 9702, 12378: 9045, 18558: 9045},
                263: {0: 9711, 12378: 9054, 18558: 9054},
                264: {0: 9720, 12378: 9063, 18558: 9063},
                265: {0: 9729, 12378: 9072, 18558: 9072},
                266: {0: 9747, 12378: 9090, 18558: 9090}}
    assert visits == expected[study], visits
    count = "seven" if counter_count == 7 else str(counter_count)
    print(f"All {sum(visits.values())} historical decisions and {count} path counters matched.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path, help="Frozen PR #232 native source directory")
    parser.add_argument("--with-history", action="store_true", help="also compare historical streams")
    arguments = parser.parse_args()
    with TemporaryDirectory() as directory:
        root = Path(directory)
        reference = compile_probe(arguments.baseline, root / "baseline")
        candidate = compile_probe(HERE, root / "candidate")
        verify_targets(reference, candidate)
        if arguments.with_history:
            verify_history(reference, candidate)
