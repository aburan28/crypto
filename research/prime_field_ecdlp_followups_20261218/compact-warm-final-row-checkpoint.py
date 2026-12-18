"""Check length-262 warm geometry and the frozen PR #248 baseline."""

import argparse
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PREVIOUS = runpy.run_path(str(HERE / "compact-warm-no-overlap-checkpoint.py"))
MODEL, LAYOUT = PREVIOUS["MODEL"], PREVIOUS["LAYOUT"]
COHORTS = {
    "target": ("", (), True, True),
    "missing offset-0 witness": ("offsetmiss", (0,), False, True),
    "final overlap mismatch": ("lastmiss", (4,), True, False),
}


def corpus(cohort="target"):
    variant = COHORTS[cohort][0]
    for prime, seed, table, identity, name, _ in PREVIOUS["corpus"]():
        shape, placement = name.split("-")
        name = f"compactthirdwarmone{variant}262{shape[-3:]}-{placement}"
        yield prime, seed, table, identity, name, MODEL["periodic_records"](table, seed, prime, name)


def verify_geometry(streams, cohort="target"):
    _, differences, offset_zero, offset_one = COHORTS[cohort]
    checked = compact = 0
    assert set(range(4)) | set(range(1, 5)) == set(range(5))
    for prime, seed, table, identity, name, records in streams:
        shape, placement = name.split("-")
        held = int(shape[-3:])
        previous = MODEL["periodic_records"](table, seed, prime, f"compactthirdwarmzero263{held}-{placement}")
        context = name, prime.bit_length(), seed
        payload = b"".join(MODEL["certificate"](identity, record) for record in records)
        assert MODEL["replay"](table, payload, 16, prime, MODEL["affine"], layout=LAYOUT), context
        for short, record, held_record in zip(MODEL["COMPACT_MIXED_SCHEDULE"], records, previous, strict=True):
            if not short:
                assert len(record) == 264 and record == held_record, context
                continue
            assert len(record) == 262 and not record[263:], context
            assert (record[:4] == record[257:261]) == offset_zero, context
            assert (record[1:5] == record[258:262]) == offset_one, context
            assert len(record[261:265]) == 1 and (record[4:5] == record[261:262]) == offset_one, context
            actual = tuple(i for i, (head, tail) in enumerate(zip(record, record[257:])) if head != tail)
            assert actual == differences, context
            assert len(record[132:260]) == 128, context
            assert sum(row != record[132 + (i - 132) % 128] for i, row in enumerate(record)) > 2, context
            compact += 1
        checked += len(records)
    assert (len(streams), checked, compact) == (36, 576, 396)
    print(f"Verified {compact} {cohort} geometries across {checked} affine records in {len(streams)} streams.",
          flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, help="Frozen PR #248 native source directory")
    arguments = parser.parse_args()
    cohorts = {cohort: list(corpus(cohort)) for cohort in COHORTS}
    for cohort, streams in cohorts.items():
        verify_geometry(streams, cohort)
    if arguments.baseline:
        prior = runpy.run_path(str(HERE / "compact-disjoint-window-checkpoint.py"))
        prior["verify_frozen_nominations"](
            [stream for streams in cohorts.values() for stream in streams],
            arguments.baseline, expected=1188, baseline_pr=248)
        PREVIOUS["measure_native_baseline"](cohorts["target"], arguments.baseline)
