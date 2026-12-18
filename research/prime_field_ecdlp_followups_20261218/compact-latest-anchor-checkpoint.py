"""Verify the latest common four-row witness corpus and time frozen PR #233."""

import argparse
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EARLIER = runpy.run_path(str(HERE / "compact-earlier-anchor-checkpoint.py"))
MODEL = runpy.run_path(str(HERE / "wide-certificate-streaming.py"))
LAYOUT = MODEL["WIDE"]


def corpus():
    shapes = tuple(product(range(280, 285), (257, 263), (257, 263), ("start", "offset")))
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for rows, held, winner, placement in shapes:
            name = f"compactthirdlatest{rows}{held}{winner}-{placement}"
            records = MODEL["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_controls(record):
    expected = ((4, (True, True)), (4, (False, False)), (4, (False, False)),
                (3, (True, True)), (5, (False, True)))
    for (label, control), (changes, matches) in zip(MODEL["compact_latest_window_controls"](record),
                                                    expected, strict=True):
        offset = len(control) - 263 - 4
        assert offset == (12 if label == "length-279 boundary" else len(record) - 267), label
        for stride, expected_match in zip((257, 263), matches, strict=True):
            assert control[4:8] == control[stride + 4:stride + 8], label
            second = control[stride + 12:stride + 16]
            assert len(second) == 4 and second != control[12:16], label
            assert sum(a != b for a, b in zip(control, control[stride:])) == changes, label
            assert (control[offset:offset + 4] == control[stride + offset:stride + offset + 4]) == expected_match, label


def verify_geometry(streams):
    count = short_count = 0
    for prime, _, table, identity, name, records in streams:
        geometry = name.removeprefix("compactthirdlatest").split("-")[0]
        rows, held, winner = (int(geometry[index:index + 3]) for index in (0, 3, 6))
        encoded = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, encoded, 16, prime, MODEL["affine"], layout=LAYOUT), name
        cold_distinct = len(set(records[0][:held]))
        verify_controls(records[3])
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == rows, name
            if not short:
                continue
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], name
            for stride in (257, 263):
                second = record[stride + 12:stride + 16]
                assert len(second) == 4 and second != record[12:16], name
                assert sum(a != b for a, b in zip(record, record[stride:])) == 4, name
            assert len(record[132:260]) == 128, name
            assert sum(row != record[132 + (index - 132) % 128]
                       for index, row in enumerate(record)) > 2, name
            offset = max(index for index in range(22) if 263 + index + 4 <= rows)
            assert 13 <= offset <= 17, name
            first = record[offset:offset + 4]
            later = record[winner + offset:winner + offset + 4]
            rival = 520 - winner
            assert len(first) == 4 and later == first, name
            assert record[rival + offset:rival + offset + 4] != first, name
            assert len(record[263 + 18:263 + 22]) < 4, name
            if winner == 263:
                assert record[257:263] == record[:6], name
            assert len(set(record[:held])) < cold_distinct, name
            short_count += 1
        count += len(records)
    assert (len(streams), count, short_count) == (360, 5760, 3960)
    print(f"Affine replay accepted {count} records in {len(streams)} streams. "
          f"All {short_count} short records had exclusive latest complete witnesses.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #233 native source directory")
    arguments = parser.parse_args()
    streams = list(corpus())
    verify_geometry(streams)
    if arguments.baseline:
        EARLIER["measure_baseline"](MODEL, streams, arguments.baseline)
