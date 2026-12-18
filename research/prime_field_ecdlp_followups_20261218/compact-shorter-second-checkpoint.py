"""Verify the length-272 corpus and time frozen PR #237."""

import argparse
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DISJOINT = runpy.run_path(str(HERE / "compact-disjoint-window-checkpoint.py"))
MODEL, LAYOUT = DISJOINT["MODEL"], DISJOINT["LAYOUT"]
EARLIER = DISJOINT["EARLIER"]


def corpus():
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for held, placement in product((257, 263), ("start", "offset")):
            name = f"compactthirdshortersecond272{held}-{placement}"
            records = MODEL["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_geometry(streams):
    record_count = target_count = 0
    assert set(range(8)) | set(range(5, 9)) == set(range(272 - 263))
    for prime, seed, table, identity, name, records in streams:
        held = int(name.split("-")[0][-3:])
        cold_distinct = len(set(records[0][:held]))
        context = (name, prime.bit_length(), seed)
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == 272, context
            if not short:
                continue
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], context
            assert len(record[269:273]) == 3 and record[269:272] != record[12:15], context
            assert not record[275:279], context
            for stride in (257, 263):
                assert sum(a != b for a, b in zip(record, record[stride:])) == 4, context
                for offset in (0, 5):
                    window = record[stride + offset:stride + offset + 4]
                    assert len(window) == 4, context
                    assert (window == record[offset:offset + 4]) == (stride == 257), context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (index - 132) % 128]
                       for index, row in enumerate(record)) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            target_count += 1
        record_count += len(records)
    assert (len(streams), record_count, target_count) == (36, 576, 396)
    print(f"Affine replay accepted {record_count} records in {len(streams)} streams. "
          f"All {target_count} targets had two exclusive disjoint witnesses.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #237 native source directory")
    args = parser.parse_args()
    streams = list(corpus())
    verify_geometry(streams)
    if args.baseline:
        DISJOINT["verify_frozen_nominations"](streams, args.baseline, expected=396, baseline_pr=237)
        EARLIER["measure_baseline"](MODEL, streams, args.baseline)
