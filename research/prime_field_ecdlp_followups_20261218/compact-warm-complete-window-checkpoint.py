"""Check length-261 warm geometry and the frozen PR #249 baseline."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-final-row-checkpoint.py"))
MODEL, LAYOUT = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"]
COHORTS = {
    "target": ("", (), False),
    "missing offset-0 witness": ("offsetmiss", (0,), False),
    "short proof within budget": ("shortfits", (), True),
}


def corpus(cohort="target"):
    variant = COHORTS[cohort][0]
    for prime, seed, table, identity, name, _ in PREVIOUS["corpus"]():
        shape, placement = name.split("-")
        name = f"compactthirdwarmwindow{variant}261{shape[-3:]}-{placement}"
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort="target"):
    _, differences, short_fits = COHORTS[cohort]
    checked = compact = 0
    assert set(range(1, 4)) < set(range(261 - 257))
    for prime, seed, table, identity, name, records in streams:
        shape, placement = name.split("-")
        held = int(shape[-3:])
        previous = MODEL["periodic_records"](table, seed, prime, f"compactthirdwarmone262{held}-{placement}")
        context = name, prime.bit_length(), seed
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record, held_record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, previous, strict=True):
            if not short:
                assert len(record) == 264 and record == held_record, context
                continue
            assert len(record) == 261 and not record[261:] and not record[263:], context
            assert len(record[257:]) == 4, context
            assert record[1:4] == record[258:261], context
            actual = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
            assert actual == differences, context
            assert record[4:8] == record[132:136] and len(record[132:260]) == 128, context
            short_changes = sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record))
            assert (short_changes <= 2) == short_fits, context
            compact += 1
        checked += len(records)
    assert (len(streams), checked, compact) == (36, 576, 396)
    print(f"Verified {compact} {cohort} geometries across {checked} affine records in {len(streams)} streams.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #249 native source directory")
    arguments = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    if arguments.baseline:
        prior = runpy.run_path(str(HERE / "compact-disjoint-window-checkpoint.py"))
        prior["verify_frozen_nominations"](
            [stream for streams in cohorts.values() for stream in streams],
            arguments.baseline, expected=1188, baseline_pr=249)
        PREVIOUS["PREVIOUS"]["measure_native_baseline"](cohorts["target"], arguments.baseline)
