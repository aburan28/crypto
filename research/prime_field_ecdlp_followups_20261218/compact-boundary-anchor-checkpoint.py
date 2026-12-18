"""Verify the offset-11 boundary corpus and time frozen PR #234."""

import argparse
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EARLIER = runpy.run_path(str(HERE / "compact-earlier-anchor-checkpoint.py"))
MODEL = runpy.run_path(str(HERE / "wide-certificate-streaming.py"))
LAYOUT = MODEL["WIDE"]


def corpus():
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for held, winner, placement in product((257, 263), (257, 263), ("start", "offset")):
            name = f"compactthirdboundary279{held}{winner}-{placement}"
            records = MODEL["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_controls(record, winner):
    targets = ((279, 4, (True, True)), (279, 4, (False, False)),
               (278, 4, (True, False)), (277, 4, (True, False)),
               (279, 3, (True, True)), (279, 5, (winner == 257, winner == 263)))
    for (label, control), (rows, changes, matches) in zip(MODEL["compact_boundary_window_controls"](record),
                                                          targets, strict=True):
        assert len(control) == rows, label
        for stride, matches_earlier in zip((257, 263), matches, strict=True):
            assert control[4:8] == control[stride + 4:stride + 8], label
            second = control[stride + 12:stride + 16]
            assert len(second) == min(4, rows - stride - 12), label
            assert second != control[12:12 + len(second)], label
            assert sum(a != b for a, b in zip(control, control[stride:])) == changes, label
            earlier = control[stride + 11:stride + 15]
            assert (earlier == control[11:15]) == matches_earlier, label


def verify_geometry(streams):
    count = short_count = 0
    for prime, _, table, identity, name, records in streams:
        geometry = name.split("-")[0]
        held, winner = int(geometry[-6:-3]), int(geometry[-3:])
        cold_distinct = len(set(records[0][:held]))
        data = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, data, 16, prime, MODEL["affine"], layout=LAYOUT), name
        verify_controls(records[3], winner)
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == 279, name
            if not short:
                continue
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], name
            assert len(record[263 + 13:263 + 17]) == 3, name
            for stride in (257, 263):
                second = record[stride + 12:stride + 16]
                assert len(second) == 4 and second != record[12:16], name
                assert sum(row != aligned for row, aligned in zip(record, record[stride:])) == 4, name
                earlier = record[stride + 11:stride + 15]
                assert len(earlier) == 4 and (earlier == record[11:15]) == (stride == winner), name
            assert len(record[132:260]) == 128, name
            assert sum(row != record[132 + (index - 132) % 128]
                       for index, row in enumerate(record)) > 2, name
            assert len(set(record[:held])) < cold_distinct, name
            short_count += 1
        count += len(records)
    assert (len(streams), count, short_count) == (72, 1152, 792)
    print(f"Affine replay accepted {count} records in {len(streams)} streams. "
          f"All {short_count} short records had exclusive complete offset-11 witnesses.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #234 native source directory")
    args = parser.parse_args()
    streams = list(corpus())
    verify_geometry(streams)
    if args.baseline:
        EARLIER["measure_baseline"](MODEL, streams, args.baseline)
