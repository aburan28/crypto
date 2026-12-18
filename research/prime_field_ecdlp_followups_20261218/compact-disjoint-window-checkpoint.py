"""Verify the two disjoint earlier windows and time frozen PR #236."""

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
        for rows, held, placement in product(range(273, 276), (257, 263), ("start", "offset")):
            name = f"compactthirddisjoint{rows}{held}-{placement}"
            records = MODEL["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_geometry(streams):
    record_count = target_count = 0
    for prime, seed, table, identity, name, records in streams:
        shape = name.split("-")[0]
        rows, held = int(shape[-6:-3]), int(shape[-3:])
        latest = rows - 267
        assert latest >= 4
        assert set(range(8)) | set(range(latest, latest + 4)) == set(range(rows - 263))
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
            assert len(record[269:273]) == 4 and record[269:273] != record[12:16], context
            assert not record[275:279], context
            for stride in (257, 263):
                assert sum(row != aligned for row, aligned in zip(record, record[stride:])) == 4, context
                for offset in (0, latest):
                    witness = record[stride + offset:stride + offset + 4]
                    assert len(witness) == 4, context
                    assert (witness == record[offset:offset + 4]) == (stride == 257), context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (index - 132) % 128]
                       for index, row in enumerate(record)) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            target_count += 1
        record_count += len(records)
    assert (len(streams), record_count, target_count) == (108, 1728, 1188)
    print(f"Affine replay accepted {record_count} records in {len(streams)} streams. "
          f"All {target_count} targets had two exclusive disjoint witnesses.", flush=True)


def verify_frozen_nominations(streams, baseline, *, expected=1188, baseline_pr=236):
    probe = runpy.run_path(str(HERE / "compact-earlier-anchor-probes.py"))
    nominated = 0
    with TemporaryDirectory() as directory:
        frozen = probe["compile_probe"](baseline, Path(directory) / "baseline")
        for _, _, _, _, name, records in streams:
            held = int(name.split("-")[0][-3:])
            for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
                if short:
                    assert probe["nomination"](frozen, record, held) == 128, name
                    nominated += 1
    assert nominated == expected
    print(f"Frozen PR #{baseline_pr} nominated 128 in all {nominated} target records.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #236 native source directory")
    args = parser.parse_args()
    streams = list(corpus())
    verify_geometry(streams)
    if args.baseline:
        verify_frozen_nominations(streams, args.baseline)
        EARLIER["measure_baseline"](MODEL, streams, args.baseline)
