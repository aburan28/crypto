"""Verify the length-270 target and both partial-window controls against PR #239."""

import argparse
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OVERLAP = runpy.run_path(str(HERE / "compact-overlapping-window-checkpoint.py"))
MODEL, LAYOUT, EARLIER = OVERLAP["MODEL"], OVERLAP["LAYOUT"], OVERLAP["EARLIER"]
SHAPES = {
    "target": "compactthirdtwopartial",
    "second agreement": "compactthirdtwopartialagree",
    "first miss": "compactthirdtwopartialfirstmiss",
}


def corpus(shape="target"):
    prefix = SHAPES[shape]
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for held, placement in product((257, 263), ("start", "offset")):
            name = f"{prefix}270{held}-{placement}"
            records = MODEL["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_geometry(streams, shape="target"):
    records_checked = short_records = 0
    first, predecessor = set(range(4)), set(range(3, 7))
    assert first & predecessor == {3}
    assert first | predecessor == set(range(270 - 263))
    for prime, seed, table, identity, name, records in streams:
        held = int(name.split("-")[0][-3:])
        context = name, prime.bit_length(), seed
        cold = records[0]
        cold_distinct = len(set(cold[:held]))
        if held == 263:
            assert cold[3:7] == cold[266:270], context
            assert not any(cold[4:8] == cold[stride + 4:stride + 8]
                           for stride in range(257, 263)), context
            assert sum(head != tail for head, tail in zip(cold, cold[263:])) <= 4, context
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == 270, context
            if not short:
                continue
            leading = [stride for stride in range(257, 264)
                       if record[4:8] == record[stride + 4:stride + 8]]
            assert leading == [257], context
            longer_first = record[267:271]
            assert len(longer_first) == 3 and (longer_first != record[4:7]) == (shape == "first miss"), context
            shorter_second = record[269:273]
            assert len(shorter_second) == 1 and (shorter_second == record[12:13]) == (shape == "second agreement"), context
            assert not record[275:279], context
            for stride in (257, 263):
                changed = tuple(i for i, (head, tail) in enumerate(zip(record, record[stride:])) if head != tail)
                assert len(changed) == 4, context
                if stride == 263 and shape != "first miss":
                    assert changed == (0, 1, 2, 3), context
                for offset in (0, 3):
                    window = record[stride + offset:stride + offset + 4]
                    assert len(window) == 4 and (window == record[offset:offset + 4]) == (stride == 257), context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record)) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            short_records += 1
        records_checked += len(records)
    assert (len(streams), records_checked, short_records) == (36, 576, 396)
    print(f"Verified {shape} on {records_checked} affine records in {len(streams)} streams "
          f"with {short_records} exact short-record geometries.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #239 native source directory")
    args = parser.parse_args()
    cohorts = {shape: list(corpus(shape)) for shape in SHAPES}
    for shape, streams in cohorts.items():
        verify_geometry(streams, shape)
    if args.baseline:
        all_streams = [stream for streams in cohorts.values() for stream in streams]
        OVERLAP["DISJOINT"]["verify_frozen_nominations"](all_streams, args.baseline, expected=1188, baseline_pr=239)
        EARLIER["measure_baseline"](MODEL, cohorts["target"], args.baseline)
