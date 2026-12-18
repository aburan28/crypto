"""Verify the warm length-263 target and two independent controls against PR #247."""

import argparse
from ctypes import CDLL
from itertools import product
from os import fsencode
from pathlib import Path
import runpy
from statistics import median
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-one-row-overlap-checkpoint.py"))
MODEL, LAYOUT, EARLIER = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"], PREVIOUS["EARLIER"]
TIMING = EARLIER["TIMING"]
COHORTS = {
    "target": ("", (), True, True),
    "missing offset-0 witness": ("offsetmiss", (0,), False, True),
    "visible first mismatch": ("firstmiss", (5,), True, False),
}


def corpus(cohort="target"):
    variant = COHORTS[cohort][0]
    for prime, seed in product(LAYOUT.primes, TIMING["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for held, placement in product((257, 263), ("start", "offset")):
            name = f"compactthirdwarmzero{variant}263{held}-{placement}"
            yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort="target"):
    _, short_changes, offset_zero_agrees, first_agrees = COHORTS[cohort]
    records_checked = short_records = 0
    assert set(range(4)) | set(range(4, 6)) == set(range(6))
    for prime, seed, table, identity, name, records in streams:
        held = int(name.split("-")[0][-3:])
        cold = records[0]
        cold_distinct = len(set(cold[:held]))
        context = name, prime.bit_length(), seed
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == (263 if short else 264), context
            if not short:
                if held == 263:
                    assert record[0] == record[263], context
                    assert not any(record[4:8] == record[stride + 4:stride + 8]
                                   for stride in range(257, 264)), context
                else:
                    changed = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
                    assert changed == (0, 2) and record[0] != record[263], context
                continue
            visible = record[261:265]
            assert len(visible) == 2 and (record[4:6] == visible) == first_agrees, context
            assert not record[267:271] and not record[269:273] and not record[275:279], context
            assert (record[:4] == record[257:261]) == offset_zero_agrees, context
            assert not record[263:], context
            assert record[1:5] == record[258:262], context
            assert not record[264:268], context
            changed = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
            assert changed == short_changes, context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record)) > 2, context
            assert sum(head != tail for head, tail in zip(record, record[128:])) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            short_records += 1
        records_checked += len(records)
    assert (len(streams), records_checked, short_records) == (36, 576, 396)
    print(f"Verified {short_records} {cohort} geometries across {records_checked} affine records in {len(streams)} streams.",
          flush=True)


def measure_native_baseline(streams, baseline):
    kernels = runpy.run_path(str(baseline / "native-packed-batches.py"))
    with TemporaryDirectory() as directory:
        root = Path(directory)
        TIMING["compile_reader"](kernels, directory)
        reader = CDLL(str(root / "verify-row-cache-segment-stream-read-ahead.so")).verify_full_bootstrap_period_reuse
        measure = TIMING["compile_native_clock"](directory)
        path = root / "certificate.bin"
        path_bytes = fsencode(path)
        print("fixture bits seed cap native_baseline_us", flush=True)
        for prime, seed, table, identity, name, records in streams:
            path.write_bytes(b"".join(MODEL["certificate"](identity, record) for record in records))
            for cap in TIMING["CAPS"]:
                samples = [measure(reader, path_bytes, table, len(table), 16, identity, prime, cap, 48)
                           for _ in range(45)]
                assert all(sample > 0 for sample in samples), (name, cap)
                print(name, prime.bit_length(), seed, cap, f"{median(samples) / 48_000:.3f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #247 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    if args.baseline:
        prior = runpy.run_path(str(HERE / "compact-disjoint-window-checkpoint.py"))
        prior["verify_frozen_nominations"](
            [stream for streams in cohorts.values() for stream in streams], args.baseline,
            expected=1188, baseline_pr=247)
        measure_native_baseline(cohorts["target"], args.baseline)
