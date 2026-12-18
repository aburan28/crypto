"""Verify the length-271 miss and agreement fixtures and time frozen PR #238."""

import argparse
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DISJOINT = runpy.run_path(str(HERE / "compact-disjoint-window-checkpoint.py"))
MODEL, LAYOUT = DISJOINT["MODEL"], DISJOINT["LAYOUT"]
EARLIER = DISJOINT["EARLIER"]


def corpus(*, agreement=False):
    prefix = "compactthirdoverlapagree" if agreement else "compactthirdoverlap"
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for held, placement in product((257, 263), ("start", "offset")):
            name = f"{prefix}271{held}-{placement}"
            records = MODEL["periodic_records"](table, seed, prime, name)
            yield prime, seed, table, identity, name, records


def verify_geometry(streams, *, agreement=False):
    records_checked = short_records = 0
    first, next_window, shared = set(range(4)), set(range(3, 7)), set(range(4, 8))
    assert first & next_window == {3}
    assert first | next_window | shared == set(range(271 - 263))
    for prime, seed, table, identity, name, records in streams:
        held = int(name.split("-")[0][-3:])
        cold_distinct = len(set(records[0][:held]))
        context = (name, prime.bit_length(), seed)
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == 271, context
            if not short:
                continue
            assert [stride for stride in range(257, 264)
                    if record[4:8] == record[stride + 4:stride + 8]] == [257, 263], context
            second = record[269:273]
            assert len(second) == 2 and (second == record[12:14]) == agreement, context
            assert not record[275:279], context
            for stride in (257, 263):
                differences = tuple(i for i, (a, b) in enumerate(zip(record, record[stride:])) if a != b)
                assert len(differences) == 4, context
                if stride == 263:
                    assert differences == (0, 1, 2, 3), context
                for offset in (0, 3):
                    window = record[stride + offset:stride + offset + 4]
                    assert len(window) == 4, context
                    assert (window == record[offset:offset + 4]) == (stride == 257), context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (index - 132) % 128]
                       for index, row in enumerate(record)) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            short_records += 1
        records_checked += len(records)
    assert (len(streams), records_checked, short_records) == (36, 576, 396)
    label = "agreement controls" if agreement else "targets"
    print(f"Affine replay accepted {records_checked} records in {len(streams)} streams. "
          f"All {short_records} {label} had both exclusive overlapping witnesses.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #238 native source directory")
    args = parser.parse_args()
    targets = list(corpus())
    controls = list(corpus(agreement=True))
    verify_geometry(targets)
    verify_geometry(controls, agreement=True)
    if args.baseline:
        DISJOINT["verify_frozen_nominations"](targets + controls, args.baseline, expected=792, baseline_pr=238)
        EARLIER["measure_baseline"](MODEL, targets, args.baseline)
