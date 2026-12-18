"""Independently verify the earlier-window corpus and measure PR #232."""

import argparse
from ctypes import CDLL
from os import fsencode
from pathlib import Path
import runpy
from statistics import median
from tempfile import TemporaryDirectory

HERE = Path(__file__).parent
CHECKPOINT = runpy.run_path(str(HERE / "compact-held-third-checkpoint.py"))
TIMING = CHECKPOINT["TIMING"]


def verify_controls(model, record):
    controls = model["compact_earlier_window_controls"](record)
    expected = (
        ((4, 4), (True, True), (True, True)),
        ((4, 4), (True, True), (False, False)),
        ((4, 4), (True, False), (False, False)),
        ((3, 3), (True, True), (False, True)),
        ((5, 5), (True, True), (False, True)),
    )
    for (label, control), (changes, complete, matches) in zip(controls, expected, strict=True):
        windows = tuple(control[stride + 18:stride + 22] for stride in (257, 263))
        assert tuple(sum(a != b for a, b in zip(control, control[stride:]))
                     for stride in (257, 263)) == changes, label
        assert tuple(len(window) == 4 for window in windows) == complete, label
        assert tuple(window == control[18:22] for window in windows) == matches, label


def verify_geometry(model, streams):
    record_count = short_count = 0
    for prime, _, table, identity, name, records in streams:
        encoded = b"".join(model["certificate"](identity, record) for record in records)
        assert model["replay"](table, encoded, 16, prime, model["affine"], layout=model["WIDE"])
        held = int(name.split("-")[0][-3:])
        cold_distinct = len(set(records[0][:held]))
        for short, record in zip(model["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            if not short:
                continue
            assert 285 <= len(record) <= 288, name
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], name
            for stride in (257, 263):
                second = record[stride + 12:stride + 16]
                assert len(second) == 4 and second != record[12:16], name
                assert sum(row != other for row, other in zip(record, record[stride:])) == 4, name
            assert len(record[132:260]) == 128, name
            assert sum(row != record[132 + (index - 132) % 128]
                       for index, row in enumerate(record)) > 2, name
            first, second = (record[stride + 18:stride + 22] for stride in (257, 263))
            assert len(first) == len(second) == 4, name
            assert record[18:22] == second and record[18:22] != first, name
            assert len(record[257 + 22:257 + 26]) == 4, name
            assert len(record[263 + 22:263 + 26]) == len(record) - 285, name
            if held == 263:
                assert len(set(record[:held])) < cold_distinct, name
            short_count += 1
        verify_controls(model, records[3])
        record_count += len(records)
    assert (len(streams), record_count, short_count) == (144, 2304, 1584)
    print(f"Affine replay accepted {record_count} records. "
          f"All {short_count} short records had exclusive earlier witnesses.", flush=True)


def measure_baseline(model, streams, baseline):
    kernels = runpy.run_path(str(baseline / "native-packed-batches.py"))
    with TemporaryDirectory() as directory:
        TIMING["compile_reader"](kernels, directory)
        library = CDLL(str(Path(directory) / "verify-row-cache-segment-stream-read-ahead.so"))
        reader = library.verify_full_bootstrap_period_reuse
        clock = TIMING["compile_native_clock"](directory)
        path = Path(directory) / "certificate.bin"
        path_bytes = fsencode(path)
        print("fixture bits seed cap baseline_us", flush=True)
        for prime, seed, table, identity, name, records in streams:
            path.write_bytes(b"".join(model["certificate"](identity, record) for record in records))
            for cap in TIMING["CAPS"]:
                samples = [clock(reader, path_bytes, table, len(table), 16, identity, prime, cap, 48)
                           for _ in range(45)]
                assert min(samples) > 0, (name, cap)
                print(name, prime.bit_length(), seed, cap, f"{median(samples) / 48_000:.3f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #232 native source directory")
    args = parser.parse_args()
    model = runpy.run_path(str(HERE / "wide-certificate-streaming.py"))
    names = tuple(name for name in TIMING["grid"](0, include_held_third=True,
                                                   include_earlier_window=True)
                  if name.startswith("compactthirdearly"))
    streams = list(CHECKPOINT["corpus"](model, names))
    verify_geometry(model, streams)
    if args.baseline:
        measure_baseline(model, streams, args.baseline)
