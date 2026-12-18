"""Verify the exclusive held third-window corpus and time the frozen baseline."""

import argparse
from itertools import product
from pathlib import Path
import runpy
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter_ns

HERE = Path(__file__).parent
STREAMING = HERE / "wide-certificate-streaming.py"
TIMING = runpy.run_path(str(HERE / "compact-third-anchor-timing.py"))


def corpus(model, names=None):
    if names is None:
        names = tuple(name for name in TIMING["grid"](0, include_held_third=True)
                      if name.startswith("compactthirdheld"))
    assert len(set(names)) == len(names) == 16
    layout = model["WIDE"]
    for prime, seed in product(layout.primes, TIMING["SEEDS"]):
        table, _ = model["KERNELS"]["fixture"](prime, seed, layout)
        identity = model["fingerprint"](table, prime, layout)
        for name in names:
            records = model["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_geometry(model, streams):
    record_count = short_count = 0
    for prime, _, table, identity, name, records in streams:
        held = int(name.split("-")[0][-3:])
        rival = 520 - held
        cold_distinct = len(set(records[0][:held]))
        payload = b"".join(model["certificate"](identity, record) for record in records)
        assert model["replay"](table, payload, 16, prime, model["affine"], layout=model["WIDE"])
        for short, record in zip(model["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if not short:
                continue
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], name
            for stride in (held, rival):
                second = record[stride + 12:stride + 16]
                assert len(second) == 4 and second != record[12:16], name
                assert sum(row != other for row, other in zip(record, record[stride:])) == 4, name
            assert len(record[132:260]) == 128, name
            assert sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record)) > 2, name
            held_third, rival_third = (record[stride + 22:stride + 26] for stride in (held, rival))
            assert len(held_third) == len(rival_third) == 4, name
            assert record[22:26] == held_third and record[22:26] != rival_third, name
            assert len(set(record[:held])) < cold_distinct, name
            short_count += 1
        record_count += len(records)
    assert (len(streams), record_count, short_count) == (144, 2304, 1584)
    print(f"Affine replay accepted {record_count} records. "
          f"All {short_count} short records had distinct held seeds and the required geometry.", flush=True)


def measure_baseline(model, streams, baseline):
    kernels = runpy.run_path(str(baseline / "native-packed-batches.py"))
    with TemporaryDirectory() as directory:
        reader = TIMING["compile_reader"](kernels, directory)
        path = Path(directory) / "certificate.bin"
        print("fixture bits seed cap baseline_us", flush=True)
        for prime, seed, table, identity, name, records in streams:
            path.write_bytes(b"".join(model["certificate"](identity, record) for record in records))
            for cap in TIMING["CAPS"]:
                samples = []
                for _ in range(45):
                    start = perf_counter_ns()
                    for _ in range(48):
                        assert TIMING["verify"](reader, cap, table, prime, path), (name, cap)
                    samples.append((perf_counter_ns() - start) / 48_000)
                print(name, prime.bit_length(), seed, cap, f"{median(samples):.3f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #231 native source directory")
    args = parser.parse_args()
    model = runpy.run_path(str(STREAMING))
    streams = list(corpus(model))
    verify_geometry(model, streams)
    if args.baseline:
        measure_baseline(model, streams, args.baseline)
