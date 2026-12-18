"""Verify the partial second-window corpus and time frozen PR #235."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
EARLIER = runpy.run_path(str(HERE / "compact-earlier-anchor-checkpoint.py"))
MODEL = runpy.run_path(str(HERE / "wide-certificate-streaming.py"))
LAYOUT = MODEL["WIDE"]


def corpus():
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for rows, held, winner, placement in product(range(276, 279), (257, 263),
                                                    (257, 263), ("start", "offset")):
            name = f"compactthirdpartial{rows}{held}{winner}-{placement}"
            records = MODEL["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_geometry(streams):
    record_count = short_count = 0
    for prime, seed, table, identity, name, records in streams:
        lengths = name.split("-")[0].removeprefix("compactthirdpartial")
        rows, held, winner = (int(lengths[index:index + 3]) for index in (0, 3, 6))
        cold_distinct = len(set(records[0][:held]))
        context = (name, prime.bit_length(), seed)
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == rows, context
            if not short:
                continue
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], context
            for stride, visible in ((257, 4), (263, rows - 275)):
                second = record[stride + 12:stride + 16]
                assert len(second) == visible and second != record[12:12 + visible], context
                assert sum(row != aligned for row, aligned in zip(record, record[stride:])) == 4, context
                offset = rows - 268
                predecessor = record[stride + offset:stride + offset + 4]
                assert len(predecessor) == 4, context
                assert (predecessor == record[offset:offset + 4]) == (stride == winner), context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (index - 132) % 128]
                       for index, row in enumerate(record)) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            short_count += 1
        record_count += len(records)
    assert (len(streams), record_count, short_count) == (216, 3456, 2376)
    print(f"Affine replay accepted {record_count} records in {len(streams)} streams. "
          f"All {short_count} short records had exclusive predecessor witnesses.", flush=True)


def verify_frozen_nominations(streams, baseline):
    probe = runpy.run_path(str(HERE / "compact-earlier-anchor-probes.py"))
    nominated = 0
    with TemporaryDirectory() as directory:
        frozen = probe["compile_probe"](baseline, Path(directory) / "baseline")
        for _, _, _, _, name, records in streams:
            held = int(name.split("-")[0][-6:-3])
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert probe["nomination"](frozen, record, held) == 128, name
                    nominated += 1
    assert nominated == 2376
    print(f"Frozen PR #235 nominated 128 in all {nominated} target records.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #235 native source directory")
    args = parser.parse_args()
    streams = list(corpus())
    verify_geometry(streams)
    if args.baseline:
        verify_frozen_nominations(streams, args.baseline)
        EARLIER["measure_baseline"](MODEL, streams, args.baseline)
