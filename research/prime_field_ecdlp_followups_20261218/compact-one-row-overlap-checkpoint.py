"""Verify the length-264 target and two independent controls against PR #246."""

import argparse
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-zero-shorter-changes-checkpoint.py"))
MODEL, LAYOUT, EARLIER = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"], PREVIOUS["EARLIER"]
COHORTS = {
    "target": ("", (), (0,), True),
    "missing offset-0 witness": ("offsetmiss", (0,), (0,), False),
    "zero changes at stride 263": ("budgetmiss", (), (), True),
}


def corpus(cohort="target"):
    variant = COHORTS[cohort][0]
    for prime, seed in product(LAYOUT.primes, EARLIER["TIMING"]["SEEDS"]):
        table, _ = MODEL["KERNELS"]["fixture"](prime, seed, LAYOUT)
        identity = MODEL["fingerprint"](table, prime, LAYOUT)
        for held, placement in product((257, 263), ("start", "offset")):
            name = f"compactthirdonerow{variant}264{held}-{placement}"
            yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort="target"):
    _, short_changes, long_changes, offset_zero_agrees = COHORTS[cohort]
    records_checked = short_records = 0
    assert set(range(1)) == set(range(264 - 263))
    assert set(range(4)) | set(range(4, 7)) == set(range(7))
    for prime, seed, table, identity, name, records in streams:
        held = int(name.split("-")[0][-3:])
        cold = records[0]
        cold_distinct = len(set(cold[:held]))
        context = name, prime.bit_length(), seed
        if held == 263:
            assert cold[0] == cold[263] and len(cold[263:]) == 1, context
            assert not any(cold[4:8] == cold[stride + 4:stride + 8]
                           for stride in range(257, 264)), context
        else:
            changed = tuple(i for i, (head, tail) in enumerate(zip(cold, cold[257:])) if head != tail)
            assert changed == (0, 2) and cold[0] != cold[263], context
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, strict=True):
            assert len(record) == 264, context
            if not short:
                continue
            assert len(record[261:265]) == 3 and record[4:7] == record[261:264], context
            assert not record[267:271] and not record[269:273] and not record[275:279], context
            assert (record[:4] == record[257:261]) == offset_zero_agrees, context
            assert len(record[263:267]) == 1, context
            assert record[1:5] == record[258:262], context
            assert not record[264:268], context
            for stride, expected in ((257, short_changes), (263, long_changes)):
                changed = tuple(i for i, (head, tail) in enumerate(zip(record, record[stride:])) if head != tail)
                assert changed == expected, context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record)) > 2, context
            assert len(set(record[:held])) < cold_distinct, context
            short_records += 1
        records_checked += len(records)
    assert (len(streams), records_checked, short_records) == (36, 576, 396)
    print(f"Verified {short_records} {cohort} geometries across {records_checked} affine records in {len(streams)} streams.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #246 native source directory")
    args = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    if args.baseline:
        prior = runpy.run_path(str(HERE / "compact-disjoint-window-checkpoint.py"))
        prior["verify_frozen_nominations"](
            [stream for streams in cohorts.values() for stream in streams], args.baseline,
            expected=1188, baseline_pr=246)
        EARLIER["measure_baseline"](MODEL, cohorts["target"], args.baseline)
